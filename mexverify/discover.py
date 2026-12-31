"""discover: find short coding exons that are conserved across species within a gene family,
then find family members whose models lack them and check the genome for the missing exon.

Inputs: samples TSV (species, genome FASTA, annotation GFF3) and a profile-HMM file for the family.
Outputs (TSV): exons.tsv, clusters.tsv, missing.tsv, plus per-species proteins/domtbl."""
import bisect
import collections
import hashlib
import math
import mmap
import multiprocessing as mp
import os
import re
import resource
import subprocess
import sys
import time
from multiprocessing.connection import wait

from . import align, evidence, junctions, multiqc
from .gff import read_cds, primary_transcripts
from .seqio import iter_fasta_bytes, opener, read_fasta, write_fasta, translate, revcomp
from .splice import train_from


def log(*a):
    sys.stderr.write(" ".join(map(str, ("[mexverify]",) + a)) + "\n")  # in one piece: species are read in parallel
    sys.stderr.flush()


class _Timer:
    """Wall time and peak memory per step -> runtime.tsv (for reporting runtime; not a result file)."""

    def __init__(self):
        self._time = time.time
        self.t0 = self.last = time.time()
        self.rows = []

    def step(self, name):
        now = self._time()
        rss = max(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
                  resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss) / 1024  # KiB -> MiB (Linux)
        self.rows.append(dict(step=name, wall_s=round(now - self.last, 1), peak_rss_mb=round(rss)))
        log(f"step {name}: {now - self.last:.1f} s")
        self.last = now

    def write(self, path):
        self.rows.append(dict(step="total", wall_s=round(self._time() - self.t0, 1),
                              peak_rss_mb=max(r["peak_rss_mb"] for r in self.rows)))
        write_tsv(path, self.rows, ["step", "wall_s", "peak_rss_mb"])


# ---------------------------------------------------------------- per species
class Region:
    """A slice of a chromosome addressed with genome coordinates (0-based string offsets, like the full
    chromosome string): Region[a:b] == chromosome[a:b] for any a >= off. Lets genome_check work on stored
    gene regions instead of whole chromosomes."""
    __slots__ = ("off", "s")

    def __init__(self, off, s):
        self.off, self.s = off, s

    def __getitem__(self, k):
        return self.s[k.start - self.off:k.stop - self.off]


_MAPS = {}  # path -> open memory map of a regions.bin (one per process, opened on first use)


class DiskRegion:
    """Same as Region, with the sequence left in a file and read through a memory map when a slice is asked for.
    Only (path, position, length) is held or sent between processes."""
    __slots__ = ("off", "path", "pos", "n")

    def __init__(self, off, path, pos, n):
        self.off, self.path, self.pos, self.n = off, path, pos, n

    def __getitem__(self, k):
        mm = _MAPS.get(self.path)
        if mm is None:
            with open(self.path, "rb") as fh:
                mm = _MAPS[self.path] = mmap.mmap(fh.fileno(), 0, access=mmap.ACCESS_READ)
        i, j, _ = slice(k.start - self.off, k.stop - self.off).indices(self.n)
        return mm[self.pos + i:self.pos + max(i, j)].decode("latin-1")


def _write_regions(fh, path, spans, seq):
    """Append the stretches of a chromosome that cover all spans to fh (overlapping spans are stored once).
    spans: {transcript: (lo, hi)}, 0-based half-open, may run past the chromosome end. Returns {transcript: DiskRegion}."""
    out, end, base = {}, -1, 0
    for t, (lo, hi) in sorted(spans.items(), key=lambda x: x[1]):
        hi = min(hi, len(seq))
        if lo >= end:  # new stretch; base = file position minus genome offset
            base, end = fh.tell() - lo, lo
        if hi > end:
            fh.write(memoryview(seq)[end:hi])
            end = hi
        out[t] = DiskRegion(lo, path, base + lo, max(0, hi - lo))
    return out


REGION_PAD = 1000


class InputError(Exception):
    """Problem with a species' input files. A plain Exception (not SystemExit) so that it also reaches the
    main process when species run in worker processes; run() turns it into an error exit."""


def _fasta_names(path, limit=200000):
    names = []
    with opener(path) as fh:
        for line in fh:
            if line.startswith(">"):
                names.append(line[1:].split()[0])
                if len(names) >= limit:
                    break
    return names


def _name_mismatch_message(sp, n_tx, gff_names, seen, genome, gff):
    """Error text for a species with no usable protein, naming the most likely cause."""
    msg = f"{sp}: 0 proteins built from {n_tx} transcripts."
    if gff_names and not seen:
        fa = _fasta_names(genome)
        g_ex, f_ex = sorted(gff_names)[:3], fa[:3]
        msg += (f" None of the sequence names in the annotation ({gff}) is a sequence name in the genome ({genome})."
                f" Annotation uses e.g. {', '.join(g_ex)}; genome uses e.g. {', '.join(f_ex) or '(no sequences)'}.")
        strip = lambda n: n.lower()[3:] if n.lower().startswith("chr") else n.lower()  # noqa: E731
        if {strip(n) for n in gff_names} & {strip(n) for n in fa}:
            msg += " The names differ only by a 'chr' prefix (e.g. chr1 vs 1)."
        msg += " Rename the sequences in one file so that both use the same names."
    else:
        msg += f" Check that the GFF3 seqids match the FASTA headers of {genome} and that CDS features are present."
    return msg


def prepare_species(sp, genome, gff, outdir, all_isoforms=False):
    """Build proteins from genome + GFF (primary isoform per gene). Returns (structures dict, regions dict).
    The genome is streamed one chromosome at a time; for every kept transcript the genomic region it spans
    (+/- REGION_PAD nt) is written to regions.bin, so that later genome checks need no second pass over the genome
    and the sequences do not have to stay in memory."""
    os.makedirs(outdir, exist_ok=True)
    regfile = os.path.abspath(os.path.join(outdir, "regions.bin"))
    _MAPS.pop(regfile, None)
    cds = read_cds(gff)
    keep = set(cds) if all_isoforms else primary_transcripts(cds)
    gene_tx = collections.defaultdict(list)
    for t2, r2 in cds.items():
        gene_tx[r2["gene"]].append(t2)
    by_chrom = collections.defaultdict(list)
    for t in keep:
        by_chrom[cds[t]["chrom"]].append(t)
    chroms = set(by_chrom)
    prots, regions, seen = {}, {}, set()
    with open(regfile, "wb") as fh:
        for name, seq in iter_fasta_bytes(genome, keep=chroms):
            seen.add(name)
            spans = {}
            for t in by_chrom[name]:
                r = cds[t]
                nt = b"".join(seq[s - 1:e] for s, e in sorted(r["segs"])).decode("latin-1")
                if r["strand"] == "-":
                    nt = revcomp(nt)
                prots[t] = translate(nt).rstrip("*")
                spans[t] = (max(0, min(s for s, _ in r["segs"]) - 1 - REGION_PAD),
                            max(e for _, e in r["segs"]) + REGION_PAD)
            regions.update(_write_regions(fh, regfile, spans, seq))
            del seq
    missing = chroms - seen
    if missing:
        log(f"{sp}: {len(missing)} GFF sequences not in genome (e.g. {sorted(missing)[:3]})")
    recs, struct = [], {}
    for t in sorted(keep):
        if t not in prots:
            continue
        r, prot = cds[t], prots[t]
        if len(prot) < 30 or prot.count("*") > 0:
            continue  # pseudogene-like / frame problems are skipped here
        recs.append((t, prot))
        struct[t] = dict(r, prot=prot,
                         iso_segs=[seg for t2 in gene_tx.get(r["gene"], [t]) for seg in cds[t2]["segs"]])
    if not recs:
        raise InputError(_name_mismatch_message(sp, len(keep), chroms, seen, genome, gff))
    write_fasta(os.path.join(outdir, "proteins.faa"), recs)
    log(f"{sp}: {len(recs)} proteins (of {len(keep)} transcripts)")
    return struct, regions


def run_hmmsearch(hmm, faa, domtbl, cpu=4, evalue="1e-5", domE="1e-4", hmmsearch="hmmsearch"):
    cmd = [hmmsearch, "--cpu", str(cpu), "-E", evalue, "--domE", domE, "--noali",
           "--domtblout", domtbl, hmm, faa]
    subprocess.run(cmd, check=True, stdout=subprocess.DEVNULL)


def read_domtbl(path):
    hits = collections.defaultdict(list)
    for l in open(path):
        if l.startswith("#"):
            continue
        f = l.split()
        name = f[3]
        hits[f[0]].append(dict(hmm=name, ali_from=int(f[17]), ali_to=int(f[18]),
                               hmm_from=int(f[15]), hmm_to=int(f[16]), hmm_len=int(f[5])))
    return hits


def exon_table(sp, struct, hits, max_exon=51, min_exon=1, groups=None):
    """Internal coding exons of min_exon to max_exon nt of family members, in protein coordinates.
    groups: {transcript: group name}, used as the family instead of the HMM names in hits (all-genes mode)."""
    rows = []
    for t, h in hits.items():
        if t not in struct:
            continue
        r = struct[t]
        segs, prot = r["segs"], r["prot"]
        fams = groups[t] if groups else ",".join(sorted({x["hmm"] for x in h}))
        pos = 0
        for i, (s, e) in enumerate(segs):
            L = e - s + 1
            a = pos // 3 + 1
            b = (pos + L - 1) // 3 + 1
            pos += L
            if i == 0 or i == len(segs) - 1 or not min_exon <= L <= max_exon:
                continue
            pep = prot[a - 1:b]
            left = prot[max(0, a - 11):a - 1]
            right = prot[b:b + 10]
            indom = [f"{x['hmm']}:{x['hmm_from'] + (a - x['ali_from'])}" for x in h
                     if a <= x["ali_to"] and b >= x["ali_from"]]
            rows.append(dict(species=sp, transcript=t, chrom=r["chrom"], strand=r["strand"],
                             start=s, end=e, exon_nt=L, exon_idx=i + 1, n_exons=len(segs),
                             prot_from=a, prot_to=b, peptide=pep, left=left, right=right,
                             families=fams, in_domain=",".join(indom)))
    return rows


# ---------------------------------------------------------------- clustering
def _sim(a, b):
    n = max(len(a), len(b), 1)
    return sum(x == y for x, y in zip(a, b)) / n


def cluster_exons(rows, min_species=3, min_sim=0.55, max_len_diff=0):
    """Greedy clustering by (family set, exon length, context similarity).
    max_len_diff: species with a similar exon of another length (see length_change) count towards min_species."""
    clusters, bucket = [], collections.defaultdict(list)  # only clusters of the same family set and length can match
    for r in sorted(rows, key=lambda r: (r["families"], r["exon_nt"], r["species"])):
        ctx = r["left"][-6:].rjust(6, "-") + r["peptide"] + r["right"][:6].ljust(6, "-")
        same = bucket[(r["families"], r["exon_nt"])]
        for c in same:
            if _sim(c["ctx"], ctx) >= min_sim:
                c["members"].append(r)
                break
        else:
            c = dict(exon_nt=r["exon_nt"], families=r["families"], ctx=ctx, members=[r])
            same.append(c)
            clusters.append(c)
    out = []
    for c in clusters:
        spp = sorted({m["species"] for m in c["members"]})
        other = _other_length_species(c, bucket, min_sim, max_len_diff) - set(spp)
        if len(spp) + len(other) < min_species:
            continue
        c["species"] = spp
        c["support"] = set(spp) | other
        c["consensus"] = collections.Counter(m["peptide"] for m in c["members"]).most_common(1)[0][0]
        out.append(c)
    out.sort(key=lambda c: (-len(c["species"]), -len(c["members"])))
    for i, c in enumerate(out, 1):
        c["id"] = f"MX{i:03d}"
    return out


STRONG = 3  # supporting species from which a call is graded strong


def support_grade(n):
    """Grade of a proposed exon by the number of other species that have it."""
    return "strong" if n >= STRONG else "weak" if n == 2 else "single"


def cannot_judge(members, best, groups, min_species=3, compared=()):
    """Models with orthologues in too few species, for which finding no missing exon says little: rows of
    cannot_judge.tsv. compared: (species, transcript) with a row in missing.tsv; those were judged and are left out.
    groups: gene groups of all-genes mode, or None (family mode: species with a best hit)."""
    if groups is not None:
        inside = collections.defaultdict(set)
        for (sp, _), g in groups.items():
            inside[g].add(sp)
    rows = []
    for sp, prots in members.items():
        for t in prots:
            have = inside.get(groups.get((sp, t)), set()) if groups is not None else set(best.get((sp, t), ()))
            n = len(have - {sp})
            if n < min_species and (sp, t) not in compared:
                rows.append(dict(species=sp, transcript=t, n_orthologue_species=n, needed=min_species))
    return rows


def _other_length_species(c, bucket, min_sim, max_len_diff):
    """Species of the clusters that hold the same exon at another length."""
    n, found = c["exon_nt"], set()
    for d in range(3, int(n * max_len_diff * 2) + 1, 3):
        for m in (n - d, n + d):
            if d <= length_change(min(n, m), max_len_diff):
                for o in bucket.get((c["families"], m), ()):
                    if _sim_one_gap(c["ctx"], o["ctx"]) >= min_sim:
                        found.update(x["species"] for x in o["members"])
    return found


# ---------------------------------------------------------------- missing exons
def _fuzzy(p):
    alts = [re.escape(p)] + [re.escape(p[:i]) + "." + re.escape(p[i + 1:]) for i in range(len(p))]
    return "(?:" + "|".join(alts) + ")"


def find_missing(clusters, proteins_by_sp, member_tx):
    """proteins_by_sp: sp -> {tx: prot} (family members only). Returns candidate rows."""
    cands = []
    for c in clusters:
        flanks = collections.Counter((m["left"][-6:], m["right"][:6]) for m in c["members"]
                                     if len(m["left"]) >= 6 and len(m["right"]) >= 6)
        have = {(m["species"], m["transcript"]) for m in c["members"]}
        gapmax = max(1, c["exon_nt"] // 9)
        seen = set()
        for (lf, rf), _ in flanks.most_common(8):
            rx = re.compile(_fuzzy(lf) + "(.{0,%d})" % gapmax + _fuzzy(rf))
            for sp, prots in proteins_by_sp.items():
                for t, p in prots.items():
                    if (sp, t) in have or (sp, t) in seen:
                        continue
                    m = rx.search(p)
                    if m:
                        seen.add((sp, t))
                        cands.append(dict(cluster=c["id"], species=sp, transcript=t,
                                          junction_aa=m.start(1) + 1, gap=m.group(1),
                                          exon_nt=c["exon_nt"], consensus=c["consensus"]))
    return cands


CALL_SCORE = 0.5  # peptide similarity from which a candidate is called
VERY_SHORT_NT = 15  # up to this length chance matches in long introns are common, so the splice score decides
MIN_NT_OTHER_LENGTH = 31  # shorter exons are only searched at the partner's length


def length_change(n, max_len_diff):
    """Largest length difference (nt, whole codons) searched for an exon of n nt."""
    return int(n * max_len_diff) // 3 * 3 if n >= MIN_NT_OTHER_LENGTH else 0


def _other_lengths(intr, n, change):
    """(start, length) of every AG-[ACGT]-GT stretch whose length differs from n by up to change nt, in codons."""
    if not change:
        return
    ends = [m.start() for m in re.finditer("(?=GT)", intr)]
    for m in re.finditer("(?=AG)", intr):
        s = m.start() + 2
        for e in ends[bisect.bisect_left(ends, s + n - change):bisect.bisect_right(ends, s + n + change)]:
            if e - s != n and (e - s - n) % 3 == 0 and not intr[s:e].strip("ACGT"):
                yield s, e - s


def _sim_one_gap(a, b):
    """Identity of two peptides aligned with one gap at the best place, over the longer length."""
    if len(a) > len(b):
        a, b = b, a
    d = len(b) - len(a)
    best = same = sum(x == y for x, y in zip(a, b[d:]))  # gap before the first residue
    for i, x in enumerate(a):
        same += (x == b[i]) - (x == b[i + d])
        best = max(best, same)
    return best / max(1, len(b))


def confidence(nt, splice_score, splice):
    """Label of a missing_exon_in_genome call: 'low' when the exon is very short and its splice sites score below
    the species' cut-off, 'unscored' when it is very short and there is no score, else 'high'."""
    if nt > VERY_SHORT_NT:
        return "high"
    if splice is None or splice_score is None:
        return "unscored"
    return "high" if splice_score >= splice.cutoff else "low"


def genome_check(cand, struct, genome, flank=20, splice=None, splice_filter=False, max_len_diff=0):
    """Look in the intron at the junction nearest junction_aa for AG-[L nt]-GT that encodes a
    peptide similar to the consensus, in the reading frame of the model.
    splice: optional SpliceModel; its score breaks ties between equally similar candidates and sets the confidence
    label. splice_filter: drop candidates below its cut-off before the best one is chosen.
    max_len_diff: when nothing is called at the partner's exon length, also try lengths that differ by up to this
    share of it (whole codons, exons of >= 31 nt)."""
    r = struct[cand["transcript"]]
    segs, strand, seq = r["segs"], r["strand"], genome[r["chrom"]]
    L = cand["exon_nt"]
    target_nt = (cand["junction_aa"] - 1) * 3
    cum, best = 0, None
    for i in range(len(segs) - 1):
        cum += segs[i][1] - segs[i][0] + 1
        d = abs(cum - target_nt)
        if best is None or d < best[0]:
            best = (d, i, cum)
    if best is None or best[0] > 9:
        return dict(verdict="no_intron_at_junction")
    _, i, cum = best
    if strand == "+":
        a, b = segs[i][1] + 1, segs[i + 1][0] - 1
        intr = seq[a - 1:b]
        up = seq[segs[i][1] - (cum % 3):segs[i][1]] if cum % 3 else ""
        down = seq[segs[i + 1][0] - 1:segs[i + 1][0] + 2]
    else:
        a, b = segs[i + 1][1] + 1, segs[i][0] - 1
        intr = revcomp(seq[a - 1:b])
        up = revcomp(seq[segs[i][0] - 1:segs[i][0] - 1 + (cum % 3)]) if cum % 3 else ""
        down = revcomp(seq[segs[i + 1][1] - 3:segs[i + 1][1]])
    def genome_pos(s, n):
        return (a + s, a + s + n - 1) if strand == "+" else (b - s - n + 1, b - s)

    def look(spans, sim):
        """Candidates [(peptide score, splice score, aa, nt, g_start, g_end)] among intron spans (start, length)."""
        hits = []
        for s, n in spans:
            if s < flank or len(intr) - (s + n) < flank:
                continue
            nt = up + intr[s:s + n]
            extra = (3 - len(nt) % 3) % 3
            aa = translate(nt + down[:extra])
            if "*" in aa:
                continue
            gs, ge = genome_pos(s, n)
            sp = None
            if splice is not None:
                sp = splice.score(seq, gs, ge, strand)
                if splice_filter and (sp is None or sp < splice.cutoff):
                    continue
            hits.append((sim(aa, cand["consensus"]), -math.inf if sp is None else sp, aa, intr[s:s + n], gs, ge))
        return sorted(hits, reverse=True)

    hits = look(((m.start() + 2, L) for m in re.finditer("(?=AG([ACGT]{%d})GT)" % L, intr)), _sim)
    if (not hits or hits[0][0] < CALL_SCORE) and max_len_diff:
        other = look(_other_lengths(intr, L, length_change(L, max_len_diff)), _sim_one_gap)
        if other and other[0][0] >= CALL_SCORE:  # another length only ever adds a call
            hits = other
    if not hits:
        return dict(verdict="not_found", intron_len=len(intr), n_candidates=0)
    sc, sp, aa, nt, gs, ge = hits[0]
    verdict = "missing_exon_in_genome" if sc >= CALL_SCORE else ("weak_match" if sc >= 0.3 else "not_found")
    if verdict == "missing_exon_in_genome" and any(abs(s0 - gs) <= 3 and abs(e0 - ge) <= 3 for s0, e0 in r.get("iso_segs", [])):
        verdict = "in_other_isoform"  # another annotated isoform of this gene already has the exon
    out = dict(verdict=verdict, intron_len=len(intr), n_candidates=len(hits), score=round(sc, 2),
               found_aa=aa, found_nt=nt, chrom=r["chrom"], g_start=gs, g_end=ge, strand=strand)
    if verdict == "missing_exon_in_genome":
        out["length_diff"] = len(nt) - L
        out["splice_score"] = "" if sp == -math.inf else round(sp, 2)
        out["confidence"] = confidence(len(nt), None if sp == -math.inf else sp, splice)
    return out


# ---------------------------------------------------------------- review flag
REVIEW_EXON_NT = 9  # exon length at which a partial peptide match is weak evidence on its own


def review_note(c):
    """'review_recommended' for a missing_exon_in_genome call on a 9-nt exon whose peptide match is not exact
    (score < 1.0). The flag never changes the verdict or the score. On real Arabidopsis TF intron junctions,
    which should carry no hidden exon, a VYLG-like 9-nt search scored >= 0.5 at about 1% of junctions, and every
    such chance hit scored below 1.0."""
    if c.get("verdict") == "missing_exon_in_genome" and int(c["exon_nt"]) == REVIEW_EXON_NT and float(c["score"]) < 1.0:
        return "review_recommended"
    return ""


# ---------------------------------------------------------------- driver
def write_tsv(path, rows, cols):
    with open(path, "w") as w:
        w.write("\t".join(cols) + "\n")
        for r in rows:
            w.write("\t".join(str(r.get(c, "")) for c in cols) + "\n")


def _inputs_stamp(*paths):
    """MD5 of the hmmsearch inputs, saved beside family.domtbl so --reuse only reuses results of the same inputs."""
    out = []
    for p in paths:
        h = hashlib.md5()
        with open(p, "rb") as fh:
            for b in iter(lambda: fh.read(1 << 22), b""):
                h.update(b)
        out.append(f"{h.hexdigest()}  {os.path.basename(p)}")
    return "\n".join(out) + "\n"


def _hmm_members(sp, struct, d, hmm, max_exon, min_exon, cpu, hmmsearch, reuse):
    """hmmsearch + exon table of one species. Returns (hits, exon rows, structures of the family members)."""
    dom = os.path.join(d, "family.domtbl")
    stamp_file = dom + ".inputs"
    stamp = _inputs_stamp(os.path.join(d, "proteins.faa"), hmm)
    old = open(stamp_file).read() if os.path.exists(stamp_file) else None
    if reuse and os.path.exists(dom) and old != stamp:
        log(f"{sp}: --reuse ignored, proteins or HMM changed since the saved hmmsearch run")
    if not (reuse and os.path.exists(dom) and old == stamp):
        run_hmmsearch(hmm, os.path.join(d, "proteins.faa"), dom, cpu=cpu, hmmsearch=hmmsearch)
        with open(stamp_file, "w") as fh:
            fh.write(stamp)
    hits = read_domtbl(dom)
    rows = exon_table(sp, struct, hits, max_exon, min_exon)
    log(f"{sp}: {len(hits)} family members, {len(rows)} short internal exons")
    return hits, rows, {t: struct[t] for t in hits if t in struct}


def _species_job(args):
    """prepare + hmmsearch + exon table for one species (runs in a worker process)."""
    t0 = time.time()
    sp, genome, gff, hmm, outdir, max_exon, cpu, hmmsearch, reuse, use_splice, min_exon = args
    d = os.path.join(outdir, "species", sp)
    struct, regions = prepare_species(sp, genome, gff, d)
    if hmm is None:  # all-genes mode: families are built later, from the protein search between species
        hits, rows, st = {}, [], struct
    else:
        hits, rows, st = _hmm_members(sp, struct, d, hmm, max_exon, min_exon, cpu, hmmsearch, reuse)
    info = dict(step=f"species:{sp}", wall_s=round(time.time() - t0, 1),
                peak_rss_mb=round(max(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
                                    resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss) / 1024))
    model = None
    if use_splice != "off":
        try:
            model = train_from(((struct[t], regions[t]) for t in sorted(struct)), min(max_exon, 51))
        except ValueError as err:
            if use_splice == "filter":
                raise InputError(f"{sp}: --splice filter cannot be used: {err}")
            log(f"{sp}: no splice-site scores: {err}")
    return sp, rows, st, {t: regions[t] for t in st}, info, model


def _can_fork():
    return "fork" in mp.get_all_start_methods()


def _pool(n):
    """Process pool (fork start method, so large read-only globals are shared), or None to run serially."""
    return mp.get_context("fork").Pool(n) if n > 1 and _can_fork() else None


def _send_result(conn, func, arg):
    try:
        conn.send((None, func(arg)))
    except Exception as err:  # raised again in the main process
        conn.send((err, None))
    conn.close()


def _map_fresh(func, args, jobs, progress=None):
    """func(arg) for each arg, in the order of args, each in its own process (its memory is returned at the end),
    up to jobs at a time. Processes are only forked from here, the main thread: multiprocessing.Pool with
    maxtasksperchild forks from a helper thread, and a lock held by another thread at that moment stays locked in
    the new process for ever. A process that dies without a result is reported instead of being waited for.
    progress(arg, k): called when arg is the k-th to finish."""
    progress = progress or (lambda arg, k: None)
    if jobs <= 1 or not _can_fork():
        for k, arg in enumerate(args, 1):
            res = func(arg)
            progress(arg, k)
            yield res
        return
    ctx, todo, running, done, nxt, n_done = mp.get_context("fork"), list(enumerate(args)), {}, {}, 0, 0
    total = len(todo)
    todo.reverse()
    try:
        while nxt < total:
            while todo and len(running) < jobs:
                i, arg = todo.pop()
                recv, send = ctx.Pipe(duplex=False)
                p = ctx.Process(target=_send_result, args=(send, func, arg))
                p.start()
                send.close()  # so that recv ends when the process does
                running[recv] = (i, p)
            for conn in wait(list(running)):
                i, p = running.pop(conn)
                try:
                    err, done[i] = conn.recv()
                except EOFError:
                    p.join()
                    raise InputError(f"{args[i][0]}: the worker process ended without a result (exit code {p.exitcode}; "
                                     f"-9 usually means that memory ran out: lower --jobs)")
                finally:
                    conn.close()
                p.join()
                if err is not None:
                    raise err
                n_done += 1
                progress(args[i], n_done)
            while nxt in done:
                yield done.pop(nxt)
                nxt += 1
    finally:
        for conn, (_, p) in running.items():
            p.terminate()
            p.join()
            conn.close()


MIN_LOCAL_ID = 0.55  # identity with the partner within 15 residues of the expected exon


def run(samples, hmm, outdir, max_exon=51, min_species=3, cpu=4, hmmsearch="hmmsearch",
        diamond="diamond", mode="ortholog", reuse=False, jobs=None, aligner="python", splice="label",
        min_exon=1, search="per-species", max_len_diff=0, protein_effect=False, relatives=None,
        junction_formats=(), incremental=False, min_local_id=MIN_LOCAL_ID, next_partners=False):
    """jobs: species processed in parallel (default: min(cpu, number of species)); hmmsearch threads per
    species = cpu // jobs. Outputs do not depend on cpu/jobs.
    hmm None: all-genes mode, with gene groups from reciprocal best hits in place of HMM families.
    search: "per-species" (one DIAMOND search per target species) or "pooled" (one search of all species, as in
    1.0.2; not available in all-genes mode).
    protein_effect, relatives (evidence.read_relatives()): extra columns at the end of missing.tsv.
    junction_formats: any of junctions.FORMATS; lists of the introns beside the proposed exons, one per species.
    incremental: search every pair of species on its own and keep the results (best_hits_per_pair).
    min_local_id, next_partners: see find_missing_orth()."""
    os.makedirs(outdir, exist_ok=True)
    timer = _Timer()
    below = []

    def search_species(members):
        if incremental:
            return best_hits_per_pair(members, outdir, cpu=cpu, diamond=diamond)
        return best_hits_per_species(members, outdir, cpu=cpu, diamond=diamond, reuse=reuse)

    reuse = reuse or incremental
    jobs = max(1, min(jobs or cpu, len(samples)))
    hcpu = max(1, cpu // jobs)
    tasks = [(sp, genome, gff, hmm, outdir, max_exon, hcpu, hmmsearch, reuse, splice, min_exon) for sp, genome, gff in samples]
    all_rows, structs, members, regions, models = [], {}, {}, {}, {}
    per_sp = []
    try:
        for sp, rows, st, reg, info, model in _map_fresh(
                _species_job, tasks, jobs, lambda task, k: log(f"{task[0]}: read ({k} of {len(tasks)} species)")):  # sample order is kept, so outputs match a serial run
            all_rows += rows
            structs[sp] = st
            members[sp] = {t: r["prot"] for t, r in st.items()}
            regions[sp] = reg
            models[sp] = model
            per_sp.append(info)
    except InputError as e:
        raise SystemExit(str(e))
    timer.step("species_prepare_hmmsearch")
    best = groups = None
    if hmm is None:
        best = search_species(members)
        groups = reciprocal_groups(best)
        by_sp = collections.defaultdict(dict)
        for (sp, t), g in groups.items():
            by_sp[sp][t] = g
        for sp in structs:
            all_rows += exon_table(sp, structs[sp], dict.fromkeys(by_sp[sp], ()), max_exon, min_exon, by_sp[sp])
        log(f"{len(set(groups.values()))} gene groups with {len(groups)} proteins, {len(all_rows)} short internal exons")
        timer.step("diamond_and_groups")
    timer.rows += per_sp  # per-species wall time and peak memory of the worker (species run in parallel)
    ecols = ["species", "transcript", "chrom", "strand", "start", "end", "exon_nt", "exon_idx", "n_exons",
             "prot_from", "prot_to", "peptide", "left", "right", "families", "in_domain"]
    write_tsv(os.path.join(outdir, "exons.tsv"), all_rows, ecols)
    clusters = cluster_exons(all_rows, min_species=min_species, max_len_diff=max_len_diff)
    crow = []
    for c in clusters:
        dom = collections.Counter(m["in_domain"].split(":")[0] if m["in_domain"] else "-" for m in c["members"])
        crow.append(dict(cluster=c["id"], families=c["families"], exon_nt=c["exon_nt"], consensus=c["consensus"],
                         n_species=len(c["species"]), n_members=len(c["members"]), species=",".join(c["species"]),
                         in_domain=dom.most_common(1)[0][0], context=c["ctx"]))
    write_tsv(os.path.join(outdir, "clusters.tsv"), crow,
              ["cluster", "families", "exon_nt", "consensus", "n_species", "n_members", "species", "in_domain", "context"])
    log(f"{len(clusters)} conserved short-exon clusters (>= {min_species} species)")
    timer.step("exon_clustering")
    if mode == "ortholog":
        if best is None:
            if search == "per-species":
                best = search_species(members)
            else:
                best = best_hits(members, outdir, cpu=cpu, diamond=diamond)
            timer.step("diamond_allvsall")
        cands = find_missing_orth(clusters, members, best, min_local_id, cpu, aligner, next_partners, below)
    else:
        cands = find_missing(clusters, members, None)
    timer.step("missing_exon_search")
    log(f"{len(cands)} family members lack a conserved short exon at the expected junction; checking genomes")
    support = {c["id"]: c["support"] for c in clusters}

    def check(c):  # gene regions were kept from the first pass: no second read of the genomes
        r = structs[c["species"]][c["transcript"]]
        return genome_check(c, structs[c["species"]], {r["chrom"]: regions[c["species"]][c["transcript"]]},
                            splice=models[c["species"]], splice_filter=splice == "filter", max_len_diff=max_len_diff)

    for c in cands:
        c.update(check(c))
        c["note"] = review_note(c)
        c["n_support"] = len(support[c["cluster"]] - {c["species"]})
        c["support_grade"] = support_grade(c["n_support"])
    mcols = ["cluster", "species", "transcript", "exon_nt", "consensus", "partner", "local_identity", "junction_aa", "gap", "verdict", "score",
             "found_aa", "found_nt", "chrom", "g_start", "g_end", "strand", "intron_len", "n_candidates", "note",
             "length_diff", "splice_score", "confidence", "n_support", "support_grade"]
    if protein_effect or relatives:
        mcols += add_evidence(cands, structs, regions, protein_effect, relatives, diamond, cpu, outdir)
        timer.step("evidence_columns")
    write_tsv(os.path.join(outdir, "missing.tsv"), cands, mcols)
    n = collections.Counter(c["verdict"] for c in cands)
    log("genome check:", dict(n))
    unjudged = None
    if mode == "ortholog":
        unjudged = cannot_judge(members, best, groups, min_species, {(c["species"], c["transcript"]) for c in cands})
        write_tsv(os.path.join(outdir, "cannot_judge.tsv"), unjudged,
                  ["species", "transcript", "n_orthologue_species", "needed"])
        total = sum(len(m) for m in members.values())
        log(f"cannot judge: {len(unjudged)} of {total} models have orthologues in fewer than {min_species} other "
            "species and no row in missing.tsv; that no exon is missing there is not shown (cannot_judge.tsv)")
        for r in below:
            r.update(check(r))
        write_below_limit(below, cands, min_local_id, outdir)
    repaired = write_repaired(cands, structs, regions, outdir)
    write_species_summary(list(structs), members, all_rows, clusters, cands, repaired, outdir, unjudged)
    warn_short_gaps(clusters, cands, structs)
    if junction_formats:
        for sp, (n, short) in junctions.discover_lists(cands, structs, outdir, junction_formats, insert_exons,
                                                       _without_overlaps).items():
            log(f"{sp}: {n} junctions listed" + (f", {short} gaps < {junctions.MIN_INTRON} nt left out" if short else ""))
    timer.step("genome_check_write")
    timer.write(os.path.join(outdir, "runtime.tsv"))
    return clusters, cands


# ---------------------------------------------------------------- ortholog-aware missing exons
def best_hits_per_species(proteins_by_sp, workdir, cpu=4, diamond="diamond", reuse=False):
    """best_hits with one DIAMOND search per target species that keeps the single best subject. The number of
    subjects kept is then no limit on the species that are seen, however many similar proteins there are.
    reuse: take the saved hits of a target species when its proteins and the queries are unchanged."""
    best = {}
    for k, (tsp, prots) in enumerate(proteins_by_sp.items(), 1):
        q, db, out = (os.path.join(workdir, x) for x in ("search_query.faa", "search_target", f"search_{tsp}.tsv"))
        write_fasta(db + ".faa", list(prots.items()))
        write_fasta(q, [(f"{sp}|{t}", p) for sp, d in proteins_by_sp.items() if sp != tsp for t, p in d.items()])
        stamp = _inputs_stamp(q, db + ".faa")
        if not (reuse and os.path.exists(out) and os.path.exists(out + ".inputs")
                and open(out + ".inputs").read() == stamp):
            subprocess.run([diamond, "makedb", "--in", db + ".faa", "-d", db, "--quiet"], check=True)
            subprocess.run([diamond, "blastp", "-q", q, "-d", db, "-o", out, "--quiet", "--threads", str(cpu),
                            "--more-sensitive", "--max-target-seqs", "1", "--max-hsps", "1", "--evalue", "1e-5",
                            "--outfmt", "6", "qseqid", "sseqid", "qstart", "sstart", "bitscore"], check=True)
            os.remove(db + ".dmnd")
            with open(out + ".inputs", "w") as fh:
                fh.write(stamp)
            log(f"DIAMOND against {tsp}: done ({k} of {len(proteins_by_sp)} species)")
        else:
            log(f"DIAMOND against {tsp}: taken from an earlier run ({k} of {len(proteins_by_sp)} species)")
        with open(out) as fh:
            for l in fh:
                name, st, qs, ss, bits = l.rstrip("\n").split("\t")
                key = tuple(name.split("|", 1))
                best.setdefault(key, {})[tsp] = (tsp, st, float(bits), int(qs), int(ss))
        os.remove(q)
        os.remove(db + ".faa")
    order = ((sp, t) for sp, prots in proteins_by_sp.items() for t in prots)  # row order of the pooled search
    return {k: best[k] for k in order if k in best}


def best_hits_per_pair(proteins_by_sp, workdir, cpu=4, diamond="diamond"):
    """best_hits_per_species with every ordered pair of species searched on its own (--incremental). The result of a
    pair depends on its two species only, so it is kept in <workdir>/search_pairs/<target>/<query>.tsv and taken
    again while both protein sets and the DIAMOND version stay the same: a species that is added later costs only
    the pairs it is part of, and the outcome is that of a run from scratch with this option."""
    version = subprocess.run([diamond, "version"], capture_output=True, text=True, check=True).stdout.strip()
    d = os.path.join(workdir, "search_pairs")
    os.makedirs(d, exist_ok=True)
    faa, md5 = {}, {}
    for sp, prots in proteins_by_sp.items():
        faa[sp] = os.path.join(d, f"{sp}.faa")
        write_fasta(faa[sp], [(f"{sp}|{t}", p) for t, p in prots.items()])
        md5[sp] = _inputs_stamp(faa[sp])
    best, done, kept = {}, 0, 0
    for k, tsp in enumerate(proteins_by_sp, 1):
        before = done
        os.makedirs(os.path.join(d, tsp), exist_ok=True)
        db = os.path.join(d, "target")
        have_db = False
        for sp in proteins_by_sp:
            if sp == tsp:
                continue
            out = os.path.join(d, tsp, f"{sp}.tsv")
            stamp = f"{version}\n{md5[sp]}{md5[tsp]}"
            if os.path.exists(out) and os.path.exists(out + ".inputs") and open(out + ".inputs").read() == stamp:
                kept += 1
            else:
                if os.path.exists(out + ".inputs"):
                    os.remove(out + ".inputs")
                if not have_db:
                    subprocess.run([diamond, "makedb", "--in", faa[tsp], "-d", db, "--quiet"], check=True)
                    have_db = True
                subprocess.run([diamond, "blastp", "-q", faa[sp], "-d", db, "-o", out, "--quiet", "--threads", str(cpu),
                                "--more-sensitive", "--max-target-seqs", "1", "--max-hsps", "1", "--evalue", "1e-5",
                                "--outfmt", "6", "qseqid", "sseqid", "qstart", "sstart", "bitscore"], check=True)
                with open(out + ".inputs", "w") as fh:
                    fh.write(stamp)
                done += 1
            with open(out) as fh:
                for l in fh:
                    name, target, qs, ss, bits = l.rstrip("\n").split("\t")
                    st = target.split("|", 1)[1]
                    best.setdefault(tuple(name.split("|", 1)), {})[tsp] = (tsp, st, float(bits), int(qs), int(ss))
        if have_db:
            os.remove(db + ".dmnd")
        log(f"DIAMOND against {tsp}: done ({k} of {len(proteins_by_sp)} species; {done - before} of "
            f"{len(proteins_by_sp) - 1} searches run, the others taken from an earlier run)")
    for f in faa.values():
        os.remove(f)
    log(f"DIAMOND: {done} pairs of species searched, {kept} taken from an earlier run")
    order = ((sp, t) for sp, prots in proteins_by_sp.items() for t in prots)  # row order of the pooled search
    return {k: best[k] for k in order if k in best}


def reciprocal_groups(best):
    """Gene groups for all-genes mode: connected components of reciprocal best hits between species.
    Returns {(sp, tx): group name}; proteins without a reciprocal best hit are left out."""
    parent = {}

    def find(x):
        parent.setdefault(x, x)
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    for q, hits in best.items():
        for h in hits.values():
            back = best.get((h[0], h[1]), {}).get(q[0])
            if back and back[1] == q[1]:
                a, b = sorted((find(q), find((h[0], h[1]))))
                parent[b] = a
    names, out = {}, {}
    for k in sorted(parent):
        out[k] = names.setdefault(find(k), f"G{len(names) + 1:06d}")
    return out


def best_hits(proteins_by_sp, workdir, cpu=4, diamond="diamond"):
    """All-vs-all DIAMOND within the family. Returns {(sp,tx): {target_sp: (sp2,tx2,bits,qs,ss)}}.
    No limit on targets per query (--max-target-seqs 0): with a limit, same-species paralogs of a large family
    could push every hit of another species out of the reported list without a warning."""
    faa = os.path.join(workdir, "family_all.faa")
    recs = [(f"{sp}|{t}", p) for sp, d in proteins_by_sp.items() for t, p in d.items()]
    write_fasta(faa, recs)
    db = os.path.join(workdir, "family_all")
    subprocess.run([diamond, "makedb", "--in", faa, "-d", db, "--quiet"], check=True)
    out = os.path.join(workdir, "family_allvsall.tsv")
    subprocess.run([diamond, "blastp", "-q", faa, "-d", db, "-o", out, "--quiet", "--threads", str(cpu),
                    "--more-sensitive", "--max-target-seqs", "0", "--evalue", "1e-5",
                    "--outfmt", "6", "qseqid", "sseqid", "pident", "qstart", "qend", "sstart", "send", "bitscore"],
                   check=True)
    best = collections.defaultdict(dict)
    for l in open(out):
        q, s, pid, qs, qe, ss, se, bits = l.split("\t")
        qsp, qt = q.split("|", 1)
        ssp, st = s.split("|", 1)
        if qsp == ssp:
            continue
        bits = float(bits)
        cur = best[(qsp, qt)].get(ssp)
        if cur is None or bits > cur[2]:
            best[(qsp, qt)][ssp] = (ssp, st, bits, int(qs), int(ss))
    return best


def _locate_gap(pprot, cwin, c0, a0, b0, w0, sw=None):
    """Find where the partner exon [a0,b0] falls in the candidate window. Returns (jl, jr, pairs) with jl/jr the
    candidate positions of the residues just before/after the exon, or None if the candidate carries extra
    residues there (no deletion) or the flanks do not align. Tries one alignment over the whole window first,
    then the two flanks aligned separately (a deletion can stop a single local alignment at the exon)."""
    if sw is None:
        sw = align.sw
    gmax = max(1, (b0 - a0 + 1) // 3)
    pwin = pprot[w0:b0 + 41]
    _, pairs = sw(pwin, cwin)
    amap = {pi + w0: cj + c0 for pi, cj in pairs}
    if a0 - 1 in amap and b0 + 1 in amap:
        jl, jr = amap[a0 - 1], amap[b0 + 1]
        return (jl, jr, pairs) if 0 <= jr - jl - 1 <= gmax else None
    lseg, rseg = pprot[w0:a0], pprot[b0 + 1:b0 + 41]
    if not lseg or not rseg:
        return None
    _, lp = sw(lseg, cwin)
    _, rp = sw(rseg, cwin)
    lp = [(pi + w0, cj + c0) for pi, cj in lp if pi + w0 >= a0 - 10]
    rp = [(pi + b0 + 1, cj + c0) for pi, cj in rp if pi + b0 + 1 <= b0 + 10]
    if not lp or not rp:
        return None
    (pl, jl), (pr, jr) = lp[-1], rp[0]
    if jr <= jl:
        return None
    gap = (jr - jl - 1) - ((a0 - 1 - pl) + (pr - b0 - 1))
    if gap > gmax:
        return None
    jl = jl + (a0 - 1 - pl)
    return jl, jr, [(pi - w0, cj - c0) for pi, cj in lp + rp]


_ORTH = {}  # read-only data shared with forked workers of find_missing_orth


def _orth_cluster(ci):
    """(candidates, below) for one cluster (identical logic to the serial loop; clusters are independent).
    below: models whose gap was located but whose identity with the partner is under the limit."""
    sw = align.get_aligner(_ORTH["aligner"])
    c = _ORTH["clusters"][ci]
    proteins_by_sp, best, idx, rank = _ORTH["proteins"], _ORTH["best"], _ORTH["idx"], _ORTH["rank"]
    min_local_id = _ORTH["min_local_id"]
    out, below = [], []
    mem = {(m["species"], m["transcript"]): m for m in c["members"]}
    L = c["exon_nt"]
    # queries whose best hit in some species is a cluster member, in the order of `best`
    qs = sorted({q for k in mem for q in idx.get(k, ())}, key=rank.__getitem__)
    for (sp, t) in qs:
        if (sp, t) in mem:
            continue
        partners = [h for h in best[(sp, t)].values() if (h[0], h[1]) in mem]
        partners.sort(key=lambda x: -x[2])  # stable: the first of equal scores stays first
        cprot = proteins_by_sp[sp][t]
        closest = None
        for h in partners if _ORTH["next_partners"] else partners[:1]:
            m = mem[(h[0], h[1])]
            pprot = proteins_by_sp[h[0]][h[1]]
            a0, b0 = m["prot_from"] - 1, m["prot_to"] - 1
            w0 = max(0, a0 - 40)
            pwin = pprot[w0:b0 + 41]
            # rough position in candidate from the DIAMOND hit offsets (h[3]=qstart in candidate, h[4]=sstart in partner)
            j = h[3] - 1 + (a0 - (h[4] - 1))
            c0 = max(0, j - 80)
            cwin = cprot[c0:j + 80]
            if len(cwin) < 20:
                continue
            res = _locate_gap(pprot, cwin, c0, a0, b0, w0, sw)
            if res is None:
                continue
            jl, jr, pairs = res
            near = [(pi, cj) for pi, cj in pairs if a0 - 15 <= pi + w0 <= b0 + 15]
            ident = sum(pwin[pi] == cwin[cj] for pi, cj in near) / max(1, len(near))
            row = dict(cluster=c["id"], species=sp, transcript=t, junction_aa=jl + 2,
                       gap=cprot[jl + 1:jr], exon_nt=L, consensus=m["peptide"] or c["consensus"],
                       partner=f"{h[0]}|{h[1]}")
            if ident >= min_local_id:
                out.append(dict(row, local_identity=round(ident, 2)))
                break
            if closest is None or ident > closest[0]:
                closest = ident, dict(row, local_identity=round(ident, 3), n_partners=len(partners))
        else:
            if closest:
                below.append(closest[1])
    return out, below


def find_missing_orth(clusters, proteins_by_sp, best, min_local_id=MIN_LOCAL_ID, jobs=1, aligner="python",
                      next_partners=False, below=None):
    """Clusters are processed independently (in parallel when jobs > 1) and results concatenated in cluster
    order, so the output is the same for any number of jobs.
    A model is compared with its partner of the highest bit score in the cluster; next_partners: when that one
    gives no gap or an identity under min_local_id, with the others in the order of their scores, and the first
    that passes is used. below: a list that takes the models left out by min_local_id alone."""
    idx = collections.defaultdict(list)  # partner (sp, tx) -> queries having it as a best hit
    for q, hits in best.items():
        for h in hits.values():
            idx[(h[0], h[1])].append(q)
    _ORTH.update(clusters=clusters, proteins=proteins_by_sp, best=best, idx=idx,
                 rank={q: i for i, q in enumerate(best)}, min_local_id=min_local_id, aligner=aligner,
                 next_partners=next_partners)
    try:
        pool = _pool(min(jobs, len(clusters)))
        order = range(len(clusters))
        if pool:
            with pool:
                parts = pool.map(_orth_cluster, order, chunksize=1)
        else:
            parts = [_orth_cluster(i) for i in order]
    finally:
        _ORTH.clear()
    if below is not None:
        below += [r for _, part in parts for r in part]
    return [c for part, _ in parts for c in part]


def write_below_limit(below, cands, min_local_id, outdir):
    """below_identity_limit.tsv: gene models left out by the identity limit, which have no row in missing.tsv for
    this cluster. genome_check is the verdict that genome_check() gives for them, for information: it makes no call and
    no repaired model. same_exon_in_missing: missing.tsv has a call at the same place, from another cluster."""
    judged = {(c["species"], c["transcript"]) for c in cands}
    place = lambda c: (c["species"], c["chrom"], c["strand"], c["g_start"], c["g_end"])  # noqa: E731
    called = {place(c) for c in cands if c.get("verdict") == "missing_exon_in_genome"}
    n_new = 0
    for r in below:
        r["limit"] = min_local_id
        r["other_row_in_missing"] = "yes" if (r["species"], r["transcript"]) in judged else "no"
        r["genome_check"], r["same_exon_in_missing"] = r["verdict"], ""
        if r["verdict"] == "missing_exon_in_genome":
            r["same_exon_in_missing"] = "yes" if place(r) in called else "no"
            n_new += r["same_exon_in_missing"] == "no"
    write_tsv(os.path.join(outdir, "below_identity_limit.tsv"), below,
              ["cluster", "species", "transcript", "exon_nt", "consensus", "partner", "local_identity", "limit",
               "n_partners", "junction_aa", "gap", "other_row_in_missing", "genome_check", "score", "found_aa",
               "chrom", "g_start", "g_end", "strand", "confidence", "same_exon_in_missing"])
    log(f"identity limit: {len({(r['species'], r['transcript']) for r in below})} models were left out because they "
        f"match the partner by less than {min_local_id} around the exon; the genome holds a "
        f"matching exon for {n_new} rows that no call covers (below_identity_limit.tsv, not counted as calls)")


# ---------------------------------------------------------------- repaired models
def insert_exons(segs, exons):
    """Coding segments with the exons [(g_start, g_end), ...] added inside introns; None if one does not fit."""
    segs = list(segs)
    for gs, ge in exons:
        lo_hi = [(min(a, b), max(a, b)) for a, b in zip(segs, segs[1:])]
        for i, (x, y) in enumerate(lo_hi):  # x, y: the two exons around an intron (genomic order inside each)
            left, right = sorted([x, y])
            if left[1] < gs and ge < right[0]:
                segs.insert(i + 1, (gs, ge))
                break
        else:
            return None
    return segs


def repair_model(r, region, exons):
    """Insert genome-confirmed exons [(g_start, g_end), ...] into model r. Returns (segs, cds_nt, protein)."""
    segs = insert_exons(r["segs"], exons)
    if segs is None:
        return None
    nt = "".join(region[s - 1:e] for s, e in sorted(segs))
    if r["strand"] == "-":
        nt = revcomp(nt)
    return segs, nt, translate(nt)


def _without_overlaps(calls):
    """Calls of one transcript without those that overlap a better call at other coordinates (two clusters can
    propose different exons for the same place; only one can be inserted)."""
    kept = []
    for c in sorted(calls, key=lambda c: (-c.get("score", 0), abs(c.get("length_diff", 0)))):
        if all((c["g_start"], c["g_end"]) == (k["g_start"], k["g_end"]) or c["g_end"] < k["g_start"]
               or k["g_end"] < c["g_start"] for k in kept):
            kept.append(c)
    return [c for c in calls if any(c is k for k in kept)]


def add_evidence(cands, structs, regions, protein_effect, relatives, diamond, cpu, outdir):
    """Evidence columns for every missing_exon_in_genome call. The model with the exon also holds the other exons
    inserted into the same transcript, as in the repaired models. Returns the column names."""
    calls = collections.OrderedDict()
    for c in cands:
        if c.get("verdict") == "missing_exon_in_genome":
            calls.setdefault((c["species"], c["transcript"]), []).append(c)
    items = []
    for (sp, t), cs in calls.items():
        r, region = structs[sp][t], regions[sp][t]
        kept = {(c["g_start"], c["g_end"]) for c in _without_overlaps(cs)}
        for c in cs:
            exon = (c["g_start"], c["g_end"])
            res = repair_model(r, region, sorted(kept) if exon in kept else [exon])
            full = evidence.Model(res[0], r["strand"]) if res else None
            items.append((c, sp, full, evidence.Model(r["segs"], r["strand"]) if res else None, exon, region, True))
    both = sorted({x[0] for x in relatives or ()} & set(structs))
    if both:
        log(f"--relatives: {', '.join(both)} also in --samples: calls start from exons shared by the samples, so "
            "for these the conservation columns are not independent evidence")
    return evidence.annotate(items, protein_effect, relatives, diamond, cpu, outdir)


def warn_short_gaps(clusters, cands, structs):
    """Warn about conserved exons that border a gap too short to be an intron (an annotation artefact), and name the
    calls that rest on such an exon."""
    bad = collections.defaultdict(set)  # cluster -> members beside a short gap
    exons = set()
    for c in clusters:
        for m in c["members"]:
            x = (m["start"], m["end"])
            if x in junctions.short_gap_exons(structs[m["species"]][m["transcript"]]["segs"]):
                bad[c["id"]].add(f"{m['species']}|{m['transcript']}")
                exons.add((m["species"], m["transcript"]) + x)
    if not exons:
        return
    log(f"warning: {len(exons)} annotated exons used for comparison border a gap < {junctions.MIN_INTRON} nt, which "
        "is not an intron (often a genome-error correction in the annotation)")
    calls = [c for c in cands if c.get("verdict") == "missing_exon_in_genome" and c["partner"] in bad[c["cluster"]]]
    for c in calls:
        log(f"warning: check by hand: {c['cluster']} {c['species']} {c['transcript']} rests on such an exon "
            f"of {c['partner']}")
    if not calls:
        log("no missing_exon_in_genome call rests on one of them")


def write_repaired(cands, structs, regions, outdir):
    """Repaired models for every missing_exon_in_genome call: repaired.cds.fa, repaired.faa, repaired.gff3 and
    repaired.tsv (one row per transcript; several exons of one transcript are inserted together)."""
    todo = collections.OrderedDict()
    for c in cands:
        if c.get("verdict") == "missing_exon_in_genome":
            todo.setdefault((c["species"], c["transcript"]), []).append(c)
    rows, cds_recs, prot_recs, models = [], [], [], []
    for (sp, t), cs in todo.items():
        r = structs[sp][t]
        cs = _without_overlaps(cs)
        exons = sorted({(c["g_start"], c["g_end"]) for c in cs})
        res = repair_model(r, regions[sp][t], exons)
        rid = f"{t}.mexv"  # one ID for repaired.faa, repaired.cds.fa, repaired.gff3 and repaired.tsv
        row = dict(species=sp, transcript=t, repaired_id=rid, clusters=",".join(c["cluster"] for c in cs),
                   inserted_exons=",".join(f"{a}-{b}" for a, b in exons),
                   inserted_aa=",".join(c["found_aa"] for c in cs), old_aa=len(r["prot"]))
        if res is None:
            row.update(repaired_id="", status="not_inserted")
            rows.append(row)
            continue
        segs, nt, prot = res
        core = prot.rstrip("*")
        status = "ok"
        if len(nt) % 3:
            status = "frame_shift"
        elif "*" in core:
            status = "internal_stop"
        row.update(new_aa=len(core), status=status)
        rows.append(row)
        name = f"{rid} species={sp} repaired_from={t} status={status}"
        cds_recs.append((name, nt))
        prot_recs.append((name, core))
        models.append((sp, t, rid, r, segs, status))
    # GFF3: gene line (original gene ID, spanning its repaired mRNAs), then mRNA and CDS lines
    gene_span = collections.OrderedDict()
    for sp, t, rid, r, segs, status in models:
        lo, hi = min(a for a, _ in segs), max(b for _, b in segs)
        key = (sp, r["gene"])
        if key in gene_span:
            g = gene_span[key]
            g[1], g[2] = min(g[1], lo), max(g[2], hi)
        else:
            gene_span[key] = [r["chrom"], lo, hi, r["strand"]]
    gff, written = ["##gff-version 3"], set()
    for sp, t, rid, r, segs, status in models:
        key = (sp, r["gene"])
        if key not in written:
            chrom, glo, ghi, strand = gene_span[key]
            gff.append(f"{chrom}\tMEXverify\tgene\t{glo}\t{ghi}\t.\t{strand}\t.\tID={r['gene']};species={sp}")
            written.add(key)
        lo, hi = min(a for a, _ in segs), max(b for _, b in segs)
        gff.append(f"{r['chrom']}\tMEXverify\tmRNA\t{lo}\t{hi}\t.\t{r['strand']}\t.\t"
                   f"ID={rid};Parent={r['gene']};repaired_from={t};status={status}")
        done = 0
        for a, b in segs:  # 5'->3' order, phase from the CDS length already used
            phase = (3 - done % 3) % 3
            gff.append(f"{r['chrom']}\tMEXverify\tCDS\t{a}\t{b}\t.\t{r['strand']}\t{phase}\tParent={rid}")
            done += b - a + 1
    write_fasta(os.path.join(outdir, "repaired.cds.fa"), cds_recs)
    write_fasta(os.path.join(outdir, "repaired.faa"), prot_recs)
    with open(os.path.join(outdir, "repaired.gff3"), "w") as w:
        w.write("\n".join(gff) + "\n")
    write_tsv(os.path.join(outdir, "repaired.tsv"), rows,
              ["species", "transcript", "repaired_id", "clusters", "inserted_exons", "inserted_aa", "old_aa", "new_aa",
               "status"])
    log(f"repaired models: {sum(r['status'] == 'ok' for r in rows)} ok of {len(rows)}")
    return rows


def write_species_summary(species, members, exons, clusters, cands, repaired, outdir, unjudged=None):
    """species_summary.tsv: one row per species, counted from the other tables; the main columns are also logged."""
    count = collections.Counter
    n_exons = count(r["species"] for r in exons)
    conserved = count(sp for c in clusters for sp in {m["species"] for m in c["members"]})
    verdicts = count((c["species"], c["verdict"]) for c in cands)
    calls = [c for c in cands if c["verdict"] == "missing_exon_in_genome"]
    low = count(c["species"] for c in calls if c["confidence"] != "high")
    models = count(sp for sp, _ in {(c["species"], c["transcript"]) for c in calls})
    not_strong = count(c["species"] for c in calls if c.get("support_grade", "strong") != "strong")
    open_ = count(r["species"] for r in unjudged or ())
    status = count((r["species"], r["status"]) for r in repaired)
    rows = []
    for sp in species:
        ok, total = status[sp, "ok"], sum(n for (s, _), n in status.items() if s == sp)
        rows.append(dict(species=sp, models=len(members[sp]), short_exons=n_exons[sp], clusters_with_exon=conserved[sp],
                         missing_exons=verdicts[sp, "missing_exon_in_genome"], missing_exons_not_high=low[sp],
                         models_with_missing_exons=models[sp], repaired_ok=ok, repaired_not_ok=total - ok,
                         **{v: verdicts[sp, v] for v in ("in_other_isoform", "weak_match", "not_found",
                                                         "no_intron_at_junction")},
                         missing_exons_not_strong=not_strong[sp], cannot_judge="" if unjudged is None else open_[sp]))
    write_tsv(os.path.join(outdir, "species_summary.tsv"), rows, list(rows[0]))
    multiqc.species(os.path.join(outdir, "mexverify_"), rows)
    head = ["species", "models", "missing_exons", "models_with_missing_exons", "repaired_ok"]
    width = max(len(head[0]), *(len(sp) for sp in species))
    log("summary by species (all columns in species_summary.tsv):")
    for r in [dict(zip(head, head))] + rows:
        log("  " + str(r[head[0]]).ljust(width) + "".join(str(r[h]).rjust(len(h) + 2) for h in head[1:]))

"""discover: find short coding exons that are conserved across species within a gene family,
then find family members whose models lack them and check the genome for the missing exon.

Inputs: samples TSV (species, genome FASTA, annotation GFF3) and a profile-HMM file for the family.
Outputs (TSV): exons.tsv, clusters.tsv, missing.tsv, plus per-species proteins/domtbl."""
import collections
import os
import re
import subprocess
import sys

from .gff import read_cds, primary_transcripts
from .seqio import iter_fasta, opener, read_fasta, write_fasta, translate, revcomp


def log(*a):
    print("[mexverify]", *a, file=sys.stderr, flush=True)


class _Timer:
    """Wall time and peak memory per step -> runtime.tsv (for reporting runtime; not a result file)."""

    def __init__(self):
        import time
        self._time = time.time
        self.t0 = self.last = time.time()
        self.rows = []

    def step(self, name):
        import resource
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
    (+/- REGION_PAD nt) is kept so that later genome checks need no second pass over the genome."""
    os.makedirs(outdir, exist_ok=True)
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
    for name, seq in iter_fasta(genome, keep=chroms):
        seen.add(name)
        for t in by_chrom[name]:
            r = cds[t]
            nt = "".join(seq[s - 1:e] for s, e in sorted(r["segs"]))
            if r["strand"] == "-":
                nt = revcomp(nt)
            prots[t] = translate(nt).rstrip("*")
            lo = max(0, min(s for s, _ in r["segs"]) - 1 - REGION_PAD)
            hi = max(e for _, e in r["segs"]) + REGION_PAD
            regions[t] = Region(lo, seq[lo:hi])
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


def exon_table(sp, struct, hits, max_exon=51):
    """Internal coding exons <= max_exon nt of family members, in protein coordinates."""
    rows = []
    for t, h in hits.items():
        if t not in struct:
            continue
        r = struct[t]
        segs, prot = r["segs"], r["prot"]
        fams = ",".join(sorted({x["hmm"] for x in h}))
        pos = 0
        for i, (s, e) in enumerate(segs):
            L = e - s + 1
            a = pos // 3 + 1
            b = (pos + L - 1) // 3 + 1
            pos += L
            if i == 0 or i == len(segs) - 1 or L > max_exon:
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


def cluster_exons(rows, min_species=3, min_sim=0.55):
    """Greedy clustering by (family set, exon length, context similarity)."""
    clusters = []
    for r in sorted(rows, key=lambda r: (r["families"], r["exon_nt"], r["species"])):
        ctx = r["left"][-6:].rjust(6, "-") + r["peptide"] + r["right"][:6].ljust(6, "-")
        for c in clusters:
            if c["exon_nt"] == r["exon_nt"] and c["families"] == r["families"] and _sim(c["ctx"], ctx) >= min_sim:
                c["members"].append(r)
                break
        else:
            clusters.append(dict(exon_nt=r["exon_nt"], families=r["families"], ctx=ctx, members=[r]))
    out = []
    for c in clusters:
        spp = sorted({m["species"] for m in c["members"]})
        if len(spp) < min_species:
            continue
        c["species"] = spp
        c["consensus"] = collections.Counter(m["peptide"] for m in c["members"]).most_common(1)[0][0]
        out.append(c)
    out.sort(key=lambda c: (-len(c["species"]), -len(c["members"])))
    for i, c in enumerate(out, 1):
        c["id"] = f"MX{i:03d}"
    return out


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


def genome_check(cand, struct, genome, flank=20):
    """Look in the intron at the junction nearest junction_aa for AG-[L nt]-GT that encodes a
    peptide similar to the consensus, in the reading frame of the model."""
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
    hits = []
    for m in re.finditer("(?=AG([ACGT]{%d})GT)" % L, intr):
        s = m.start() + 2
        if s < flank or len(intr) - (s + L) < flank:
            continue
        nt = up + m.group(1)
        extra = (3 - len(nt) % 3) % 3
        aa = translate(nt + down[:extra])
        if "*" in aa:
            continue
        score = _sim(aa, cand["consensus"])
        if strand == "+":
            gs, ge = a + s, a + s + L - 1
        else:
            ge = b - s
            gs = ge - L + 1
        hits.append((score, aa, m.group(1), gs, ge))
    hits.sort(reverse=True)
    if not hits:
        return dict(verdict="not_found", intron_len=len(intr), n_candidates=0)
    sc, aa, nt, gs, ge = hits[0]
    verdict = "missing_exon_in_genome" if sc >= 0.5 else ("weak_match" if sc >= 0.3 else "not_found")
    if verdict == "missing_exon_in_genome" and any(abs(s0 - gs) <= 3 and abs(e0 - ge) <= 3 for s0, e0 in r.get("iso_segs", [])):
        verdict = "in_other_isoform"  # another annotated isoform of this gene already has the exon
    return dict(verdict=verdict, intron_len=len(intr), n_candidates=len(hits), score=round(sc, 2),
                found_aa=aa, found_nt=nt, chrom=r["chrom"], g_start=gs, g_end=ge, strand=strand)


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
    import hashlib
    out = []
    for p in paths:
        h = hashlib.md5()
        with open(p, "rb") as fh:
            for b in iter(lambda: fh.read(1 << 22), b""):
                h.update(b)
        out.append(f"{h.hexdigest()}  {os.path.basename(p)}")
    return "\n".join(out) + "\n"


def _species_job(args):
    """prepare + hmmsearch + exon table for one species (runs in a worker process)."""
    import resource
    import time
    t0 = time.time()
    sp, genome, gff, hmm, outdir, max_exon, cpu, hmmsearch, reuse = args
    d = os.path.join(outdir, "species", sp)
    struct, regions = prepare_species(sp, genome, gff, d)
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
    rows = exon_table(sp, struct, hits, max_exon)
    log(f"{sp}: {len(hits)} family members, {len(rows)} short internal exons")
    st = {t: struct[t] for t in hits if t in struct}
    info = dict(step=f"species:{sp}", wall_s=round(time.time() - t0, 1),
                peak_rss_mb=round(max(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
                                    resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss) / 1024))
    return sp, rows, st, {t: regions[t] for t in st}, info


def _pool(n, maxtasksperchild=None):
    """Process pool (fork start method, so large read-only globals are shared), or None to run serially."""
    import multiprocessing as mp
    if n <= 1 or "fork" not in mp.get_all_start_methods():
        return None
    return mp.get_context("fork").Pool(n, maxtasksperchild=maxtasksperchild)


def run(samples, hmm, outdir, max_exon=51, min_species=3, cpu=4, hmmsearch="hmmsearch",
        diamond="diamond", mode="ortholog", reuse=False, jobs=None, aligner="python"):
    """jobs: species processed in parallel (default: min(cpu, number of species)); hmmsearch threads per
    species = cpu // jobs. Outputs do not depend on cpu/jobs."""
    os.makedirs(outdir, exist_ok=True)
    timer = _Timer()
    jobs = max(1, min(jobs or cpu, len(samples)))
    hcpu = max(1, cpu // jobs)
    tasks = [(sp, genome, gff, hmm, outdir, max_exon, hcpu, hmmsearch, reuse) for sp, genome, gff in samples]
    pool = _pool(jobs, maxtasksperchild=1)  # fresh worker per species: memory is returned after each
    results = pool.imap(_species_job, tasks) if pool else map(_species_job, tasks)
    all_rows, structs, members, regions = [], {}, {}, {}
    per_sp = []
    try:
        for sp, rows, st, reg, info in results:  # sample order is kept, so outputs are identical to a serial run
            all_rows += rows
            structs[sp] = st
            members[sp] = {t: r["prot"] for t, r in st.items()}
            regions[sp] = reg
            per_sp.append(info)
    except InputError as e:
        if pool:
            pool.terminate()
            pool.join()
        raise SystemExit(str(e))
    if pool:
        pool.close()
        pool.join()
    timer.step("species_prepare_hmmsearch")
    timer.rows += per_sp  # per-species wall time and peak memory of the worker (species run in parallel)
    ecols = ["species", "transcript", "chrom", "strand", "start", "end", "exon_nt", "exon_idx", "n_exons",
             "prot_from", "prot_to", "peptide", "left", "right", "families", "in_domain"]
    write_tsv(os.path.join(outdir, "exons.tsv"), all_rows, ecols)
    clusters = cluster_exons(all_rows, min_species=min_species)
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
        best = best_hits(members, outdir, cpu=cpu, diamond=diamond)
        timer.step("diamond_allvsall")
        cands = find_missing_orth(clusters, members, best, jobs=cpu, aligner=aligner)
    else:
        cands = find_missing(clusters, members, None)
    timer.step("missing_exon_search")
    log(f"{len(cands)} family members lack a conserved short exon at the expected junction; checking genomes")
    for c in cands:  # gene regions were kept from the first pass: no second read of the genomes
        r = structs[c["species"]][c["transcript"]]
        c.update(genome_check(c, structs[c["species"]], {r["chrom"]: regions[c["species"]][c["transcript"]]}))
        c["note"] = review_note(c)
    mcols = ["cluster", "species", "transcript", "exon_nt", "consensus", "partner", "local_identity", "junction_aa", "gap", "verdict", "score",
             "found_aa", "found_nt", "chrom", "g_start", "g_end", "strand", "intron_len", "n_candidates", "note"]
    write_tsv(os.path.join(outdir, "missing.tsv"), cands, mcols)
    n = collections.Counter(c["verdict"] for c in cands)
    log("genome check:", dict(n))
    write_repaired(cands, structs, regions, outdir)
    timer.step("genome_check_write")
    timer.write(os.path.join(outdir, "runtime.tsv"))
    return clusters, cands


# ---------------------------------------------------------------- ortholog-aware missing exons
def best_hits(proteins_by_sp, workdir, cpu=4, diamond="diamond"):
    """All-vs-all DIAMOND within the family. Returns {(sp,tx): {target_sp: (sp2,tx2,bits,qs,ss)}}.
    No limit on targets per query (--max-target-seqs 0): with a limit, same-species paralogs of a large family
    could push every hit of another species out of the reported list without a warning."""
    from .seqio import write_fasta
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
        from .align import sw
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
    """Candidates for one cluster (identical logic to the serial loop; clusters are independent)."""
    from . import align
    sw = align.get_aligner(_ORTH["aligner"])
    c = _ORTH["clusters"][ci]
    proteins_by_sp, best, idx, rank = _ORTH["proteins"], _ORTH["best"], _ORTH["idx"], _ORTH["rank"]
    min_local_id = _ORTH["min_local_id"]
    out = []
    mem = {(m["species"], m["transcript"]): m for m in c["members"]}
    L = c["exon_nt"]
    seen = set()
    # queries whose best hit in some species is a cluster member, in the order of `best`
    qs = sorted({q for k in mem for q in idx.get(k, ())}, key=rank.__getitem__)
    for (sp, t) in qs:
        if (sp, t) in mem or (sp, t) in seen:
            continue
        hits = best[(sp, t)]
        partners = [h for h in hits.values() if (h[0], h[1]) in mem]
        if not partners:
            continue
        h = max(partners, key=lambda x: x[2])
        m = mem[(h[0], h[1])]
        pprot = proteins_by_sp[h[0]][h[1]]
        cprot = proteins_by_sp[sp][t]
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
        if ident < min_local_id:
            continue
        seen.add((sp, t))
        out.append(dict(cluster=c["id"], species=sp, transcript=t, junction_aa=jl + 2,
                        gap=cprot[jl + 1:jr], exon_nt=L, consensus=m["peptide"] or c["consensus"],
                        partner=f"{h[0]}|{h[1]}", local_identity=round(ident, 2)))
    return out


def find_missing_orth(clusters, proteins_by_sp, best, min_local_id=0.55, jobs=1, aligner="python"):
    """Clusters are processed independently (in parallel when jobs > 1) and results concatenated in cluster
    order, so the output is the same for any number of jobs."""
    idx = collections.defaultdict(list)  # partner (sp, tx) -> queries having it as a best hit
    for q, hits in best.items():
        for h in hits.values():
            idx[(h[0], h[1])].append(q)
    _ORTH.update(clusters=clusters, proteins=proteins_by_sp, best=best, idx=idx,
                 rank={q: i for i, q in enumerate(best)}, min_local_id=min_local_id, aligner=aligner)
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
    return [c for part in parts for c in part]


# ---------------------------------------------------------------- repaired models
def repair_model(r, region, exons):
    """Insert genome-confirmed exons [(g_start, g_end), ...] into model r. Returns (segs, cds_nt, protein)."""
    segs = list(r["segs"])
    for gs, ge in exons:
        lo_hi = [(min(a, b), max(a, b)) for a, b in zip(segs, segs[1:])]
        for i, (x, y) in enumerate(lo_hi):  # x, y: the two exons around an intron (genomic order inside each)
            left, right = sorted([x, y])
            if left[1] < gs and ge < right[0]:
                segs.insert(i + 1, (gs, ge))
                break
        else:
            return None
    nt = "".join(region[s - 1:e] for s, e in sorted(segs))
    if r["strand"] == "-":
        nt = revcomp(nt)
    return segs, nt, translate(nt)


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

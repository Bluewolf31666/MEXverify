"""suggest-species: the nearest species of a target that have an annotated genome, as candidates for --samples.

Reads NCBI files that the user downloaded (taxonomy and assembly summaries); fetches nothing. The species with a RefSeq
annotation come first, nearest first by the lowest taxon shared with the target. Species that are at least as near as
the last of these but have a GenBank annotation only are listed beside them, because a near one can be the better choice.
"""
import array
import contextlib
import gzip
import io
import os
import sys
import tarfile

MIN_GENES = 5000  # protein-coding genes for an assembly to count as annotated
MANY_GENES = 200000  # above this a warning is printed; bread wheat, a hexaploid, has about 104,000 in RefSeq
HOW_TO_GET = """MEXverify downloads nothing. The files are at NCBI (GROUP: plant, vertebrate_mammalian, vertebrate_other or invertebrate):
  https://ftp.ncbi.nlm.nih.gov/pub/taxonomy/taxdump.tar.gz
  https://ftp.ncbi.nlm.nih.gov/genomes/refseq/GROUP/assembly_summary.txt
  https://ftp.ncbi.nlm.nih.gov/genomes/genbank/GROUP/assembly_summary.txt
The last two have the same name: save them under different ones."""
FIELDS = ["refseq_category", "taxid", "species_taxid", "organism_name", "version_status", "assembly_level", "ftp_path",
          "annotation_provider", "annotation_date", "protein_coding_gene_count"]
COLS = ["suggested", "annotation", "species", "taxid", "shared_taxon", "shared_rank", "n_same_distance", "accession",
        "assembly_level", "protein_coding_genes", "annotation_provider", "annotation_date", "ftp_path"]


def read_assemblies(path):
    """Current assemblies with an annotation of at least MIN_GENES protein-coding genes."""
    out, at = [], None
    with (gzip.open if path.endswith(".gz") else open)(path, "rt", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if line.startswith("#"):
                if f[0].lstrip("# ") == "assembly_accession":
                    at = {k: i for i, k in enumerate(f)}
                    lack = [k for k in FIELDS if k not in at]
                    if lack:
                        raise SystemExit(f"suggest-species: {path} has no column {', '.join(lack)}")
                continue
            if at is None:
                raise SystemExit(f"suggest-species: {path} is not an NCBI assembly_summary file (no header line)")
            if len(f) < len(at):
                continue
            r = {k: f[at[k]] for k in FIELDS}
            genes = r["protein_coding_gene_count"]
            if r["version_status"] == "latest" and r["annotation_provider"] not in ("", "na") and genes.isdigit() \
                    and int(genes) >= MIN_GENES:
                out.append(dict(r, accession=f[0], genes=int(genes), taxid=int(r["species_taxid"])))
    if at is None:
        raise SystemExit(f"suggest-species: {path} is not an NCBI assembly_summary file (no header line)")
    return out


class Taxonomy:
    def __init__(self, path):
        self.path = path
        self.parent, self.rank = array.array("i"), []
        for f in self._lines("nodes.dmp"):
            t = int(f[0])
            if t >= len(self.parent):
                more = t + 1 - len(self.parent) + len(self.parent) // 4
                self.parent.extend([0] * more)
                self.rank += [None] * more
            self.parent[t], self.rank[t] = int(f[1]), sys.intern(f[2])
        self.merged = {int(f[0]): int(f[1]) for f in self._lines("merged.dmp", False)}

    def _lines(self, name, needed=True):
        with contextlib.ExitStack() as stack:
            try:
                if os.path.isdir(self.path):
                    fh = stack.enter_context(open(os.path.join(self.path, name), "rb"))
                else:
                    fh = stack.enter_context(tarfile.open(self.path)).extractfile(name)
            except (KeyError, FileNotFoundError):
                if needed:
                    raise SystemExit(f"suggest-species: no {name} in {self.path}") from None
                return
            except tarfile.TarError:
                raise SystemExit(f"suggest-species: {self.path} is not an NCBI taxdump.tar.gz") from None
            for line in io.TextIOWrapper(fh, encoding="utf-8"):
                yield [x.strip() for x in line.split("|")]

    def lineage(self, t):
        """taxids from t up to, not including, the root; empty when t is not in the taxonomy."""
        t, out = self.merged.get(t, t), []
        while 1 < t < len(self.parent) and self.parent[t]:
            out.append(t)
            t = self.parent[t]
        return out

    def names(self, wanted, query):
        """({taxid: scientific name} for wanted, taxids whose name is query; scientific names win over others)."""
        name, exact, other, query = {}, set(), set(), query.lower()
        for f in self._lines("names.dmp"):
            t, scientific = int(f[0]), f[3] == "scientific name"
            if scientific and t in wanted:
                name[t] = f[1]
            if f[1].lower() == query:
                (exact if scientific else other).add(t)
                if scientific:
                    name[t] = f[1]
        return name, exact or other


def best_assembly(rows):
    """One per species: the reference assembly, then chromosome level, then the newest annotation."""
    return max(rows, key=lambda r: (r["refseq_category"] != "na", r["assembly_level"] in ("Chromosome", "Complete Genome"),
                                    r["annotation_date"], r["accession"]))


def suggest(query, tax, assemblies, number=4):
    """(name of the target, rows, the target's own RefSeq assembly or None).
    suggested: 'yes' for the first number species, 'tie' for others as near as the last of them."""
    lineages = {r["taxid"]: tax.lineage(r["taxid"]) for r in assemblies}
    wanted = {t for lin in lineages.values() for t in lin}
    if query.isdigit():
        wanted.add(int(query))
    name, ids = tax.names(wanted, query)
    if query.isdigit():
        ids = {int(query)}
    ids = {t for t in ids if tax.lineage(t)}
    if not ids:
        raise SystemExit(f"suggest-species: '{query}' is not in the taxonomy")
    if len(ids) > 1:
        raise SystemExit(f"suggest-species: '{query}' has several taxids; give one of {', '.join(map(str, sorted(ids)))}")
    lin = tax.lineage(ids.pop())
    ranks = [tax.rank[t] for t in lin]
    if "species" not in ranks:
        raise SystemExit(f"suggest-species: '{query}' is not a species (rank: {ranks[0]})")
    k = ranks.index("species")
    target, above = lin[k], lin[k + 1:]
    title = name.get(target, query)
    own, by_species = [], {}
    for r in assemblies:
        other = lineages[r["taxid"]]
        species = next((t for t in other if tax.rank[t] == "species"), None)
        if species is None:
            continue
        if species == target:
            own.append(r)
        elif not (" x " in name.get(species, "") and title in name[species]):  # no hybrid of the target
            by_species.setdefault(species, []).append(r)
    found = {"RefSeq": [], "GenBank only": []}
    for species, rows in by_species.items():
        refseq = [r for r in rows if r["accession"].startswith("GCF_")]
        higher = set(lineages[rows[0]["taxid"]])
        distance = next((i for i, t in enumerate(above) if t in higher), None)
        if distance is None:
            continue
        r, shared = best_assembly(refseq or rows), above[distance]
        found["RefSeq" if refseq else "GenBank only"].append(
            (distance, r["assembly_level"] not in ("Chromosome", "Complete Genome"), name[species],
             dict(species=name[species], taxid=species, shared_taxon=name.get(shared, shared),
                  shared_rank=tax.rank[shared], accession=r["accession"], assembly_level=r["assembly_level"],
                  protein_coding_genes=r["genes"], annotation_provider=r["annotation_provider"],
                  annotation_date=r["annotation_date"], ftp_path=r["ftp_path"])))
    out, last = [], None
    for kind, rows in found.items():
        rows.sort(key=lambda x: x[:3])
        if kind != "RefSeq" and last is not None:
            rows = [x for x in rows if x[0] <= last]
        end = rows[:number][-1][0] if rows else 0  # ties with the last one are kept, marked as not suggested
        for i, (d, _, _, row) in enumerate(rows):
            if d <= end:
                out.append(dict(row, annotation=kind, suggested="yes" if i < number else "tie",
                                n_same_distance=sum(x[0] == d for x in rows)))
        if kind == "RefSeq" and len(rows) >= number:
            last = rows[number - 1][0]
    own = [r for r in own if r["accession"].startswith("GCF_")]
    return title, out, best_assembly(own) if own else None


def run(query, taxonomy, assembly_files, number=4, out=None):
    from .discover import log, write_tsv
    assemblies = [r for path in assembly_files for r in read_assemblies(path)]
    for kind, prefix in (("RefSeq", "GCF_"), ("GenBank", "GCA_")):
        n = sum(r["accession"].startswith(prefix) for r in assemblies)
        log(f"{n} {kind} assemblies with at least {MIN_GENES} annotated protein-coding genes" +
            ("" if n else f"; give the {kind} assembly_summary file too"))
    title, rows, own = suggest(query, Taxonomy(taxonomy), assemblies, number)
    if out:
        write_tsv(out, rows, COLS)
    show = [("species", "Species"), ("shared_taxon", "Shared taxon"), ("shared_rank", "Rank"),
            ("n_same_distance", "Same distance"), ("accession", "Assembly"), ("assembly_level", "Level"),
            ("protein_coding_genes", "Genes")]
    print(f"Nearest annotated species of {title}")
    for kind, head in (("RefSeq", "With a RefSeq annotation"),
                       ("GenBank only", "At least as near as the last one above, GenBank annotation only")):
        part = [r for r in rows if r["annotation"] == kind and r["suggested"] == "yes"]
        print(f"\n{head}:" + ("" if part else " none"))
        table = [[h for _, h in show]] + [[str(r[k]) for k, _ in show] for r in part]
        width = [max(map(len, col)) for col in zip(*table)]
        for line in table if part else ():
            print("  " + "  ".join(x.ljust(w) for x, w in zip(line, width)).rstrip())
        ties = sum(r["annotation"] == kind and r["suggested"] == "tie" for r in rows)
        if ties:
            print(f"  {ties} more species are as near as the last one. Taxonomy cannot order them: chromosome-level "
                  "assemblies are shown first, then by name." + (f" All are in {out}." if out else " --out lists all."))
    many = [r for r in rows if r["protein_coding_genes"] > MANY_GENES and (out or r["suggested"] == "yes")]
    if many:
        print(f"\nWarning: more than {MANY_GENES:,} protein-coding genes, which is unusually high. Check the annotation before "
              "you use it:\n  " + "\n  ".join(f"{r['species']} ({r['accession']}): {r['protein_coding_genes']:,}" for r in many))
    print("\nA suggestion only: nothing was downloaded, and no genome was looked at.")
    if own:
        print(f"{title} itself has a RefSeq annotation ({own['accession']}): 'mexverify pairs' compares it with yours.")
    return rows

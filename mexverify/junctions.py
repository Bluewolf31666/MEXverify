"""Splice-junction lists of the proposed exons, for RNA-seq aligners (options --star-junctions, --hisat2-junctions and
--bed-junctions of discover and pairs), and the check for gaps in an annotation that are too short to be introns.

An aligner that is not told about an exon of a few nucleotides usually aligns its reads as if the exon were absent, so
a real exon can look skipped. The lists give the introns on both sides of every proposed exon. Same introns, three
coordinate systems; the files are not interchangeable:

  STAR    --sjdbFileChrStartEnd         chrom, first intron base, last intron base, strand (1-based)
  HISAT2  --known-splicesite-infile     chrom, last base of the left exon, first base of the right exon, strand (0-based)
  BED                                   chrom, start, end, name, score, strand (0-based, half-open intron)

Some annotations (RefSeq models that correct an insertion or deletion in the genome) split one exon in two by a gap of
1-2 nt. Such a gap is not an intron, no read is spliced there, and it is never written to a list."""
import os

MIN_INTRON = 20  # shorter gaps between coding segments are not treated as introns
FORMATS = ("star", "hisat2", "bed")


def short_gap_exons(segs):
    """Coding segments of one model that border a gap shorter than MIN_INTRON."""
    s = sorted(segs)
    return {x for a, b in zip(s, s[1:]) if b[0] - a[1] - 1 < MIN_INTRON for x in (a, b)}


def beside(segs, exons):
    """Introns (first base, last base) of a model that border one of the given exons."""
    s, exons = sorted(segs), set(exons)
    return [(a[1] + 1, b[0] - 1) for a, b in zip(s, s[1:]) if a in exons or b in exons]


def line(fmt, chrom, start, end, strand):
    if fmt == "star":
        return f"{chrom}\t{start}\t{end}\t{strand}"
    if fmt == "hisat2":
        return f"{chrom}\t{start - 2}\t{end}\t{strand}"
    return f"{chrom}\t{start - 1}\t{end}\t{chrom}:{start}-{end}\t0\t{strand}"


def write(prefix, introns, formats):
    """introns: iterable of (chrom, start, end, strand), 1-based inclusive. Writes <prefix>.<format>.tsv (.bed for
    BED), sorted and without repeats. Returns (junctions written, gaps left out because they are too short)."""
    introns = set(introns)
    keep = sorted(x for x in introns if x[2] - x[1] + 1 >= MIN_INTRON)
    for fmt in formats:
        with open(prefix + (".bed" if fmt == "bed" else f".{fmt}.tsv"), "w") as w:
            w.writelines(line(fmt, *x) + "\n" for x in keep)
    return len(keep), len(introns) - len(keep)


def discover_lists(cands, structs, outdir, formats, insert, without_overlaps):
    """One list per species (each has its own genome): <outdir>/junctions.<species>.*. Every missing_exon_in_genome
    call is taken both alone and together with the other exons proposed for the same transcript."""
    calls = {}
    for c in cands:
        if c.get("verdict") == "missing_exon_in_genome":
            calls.setdefault((c["species"], c["transcript"]), []).append(c)
    introns = {sp: set() for sp in structs}
    for (sp, t), cs in calls.items():
        r = structs[sp][t]
        sets = [[(c["g_start"], c["g_end"])] for c in cs]
        sets.append(sorted({(c["g_start"], c["g_end"]) for c in without_overlaps(cs)}))
        for exons in sets:
            segs = insert(r["segs"], exons)
            if segs:
                introns[sp].update((r["chrom"], a, b, r["strand"]) for a, b in beside(segs, exons))
    return {sp: write(os.path.join(outdir, f"junctions.{sp}"), x, formats) for sp, x in introns.items()}


def pairs_lists(rows, out, formats):
    """<out without .tsv>.junctions.*: both introns of every listed exon, reference sequence names."""
    prefix = (out[:-4] if out.endswith(".tsv") else out) + ".junctions"
    return write(prefix, ((r["chrom"], a, b, r["strand"]) for r in rows
                          for a, b in ((r["skip_start"], r["start"] - 1), (r["end"] + 1, r["skip_end"]))), formats)

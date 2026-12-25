"""Counts in the custom-content format that MultiQC finds by itself (*_mqc.tsv). Copies of numbers in the result files."""
import json

SECTION = "mexverify"
SECTION_TEXT = "MEXverify: conserved short exons missing from gene models. Counts are proposals, not an error rate."


def write(path, ident, title, text, plot, rows, columns, plot_config=None):
    """rows: list of (name, {key: value}). columns: list of (key, dict(title, description[, color])).
    plot: 'table' or 'bargraph'."""
    head = dict(id=ident, parent_id=SECTION, parent_name="MEXverify", parent_description=SECTION_TEXT,
                section_name=title, description=text, plot_type=plot,
                pconfig=dict(id=ident + "_plot", title="MEXverify: " + title, **(plot_config or {})))
    if plot == "table":
        head["headers"] = {k: dict(format="{:,.0f}", **c) for k, c in columns}
    else:
        head["categories"] = {k: dict(name=c["title"], color=c["color"]) for k, c in columns}
    with open(path, "w") as w:
        for k, v in head.items():  # YAML header; JSON values are valid YAML
            w.write(f"# {k}: {json.dumps(v)}\n")
        w.write("\t".join(["Sample"] + [k for k, _ in columns]) + "\n")
        for name, r in rows:
            w.write("\t".join([name] + [str(r[k]) for k, _ in columns]) + "\n")


def species(prefix, rows):
    """rows of species_summary.tsv -> <prefix>species_mqc.tsv (table) and <prefix>missing_exons_mqc.tsv (bars)."""
    named = [(r["species"], r) for r in rows]
    write(prefix + "species_mqc.tsv", "mexverify_species", "Gene models and missing exons",
          "One row per species, from <code>species_summary.tsv</code>.", "table", named,
          [("models", dict(title="Gene models", description="Gene models examined")),
           ("clusters_with_exon", dict(title="Conserved exons", description="Conserved short exons that a model of the species has")),
           ("missing_exons", dict(title="Missing exons", description="Exons absent from the model but found in the genome")),
           ("models_with_missing_exons", dict(title="Models affected", description="Gene models with at least one missing exon")),
           ("repaired_ok", dict(title="Repaired", description="Repaired models with an intact reading frame")),
           ("repaired_not_ok", dict(title="Not repaired cleanly", description="Repaired models with a frame shift or stop, or not repaired"))],
          dict(col1_header="Species"))
    write(prefix + "missing_exons_mqc.tsv", "mexverify_missing_exons", "Missing exons by confidence",
          "Exons absent from the model but found in the genome. Low or unscored: exons of up to 15 nt whose splice sites "
          "score below the species' cut-off, or that have no score.", "bargraph",
          [(sp, dict(high=r["missing_exons"] - r["missing_exons_not_high"], other=r["missing_exons_not_high"]))
           for sp, r in named],
          [("high", dict(title="High", color="#2a78b5")), ("other", dict(title="Low or unscored", color="#e0a030"))],
          dict(ylab="Missing exons"))


RNA_CLASSES = [("included", dict(title="Included (PSI at or above the upper limit)", color="#2a78b5")),
               ("partly", dict(title="Partly included", color="#8fbfe0")),
               ("skipped", dict(title="Mostly skipped (PSI at or below the lower limit)", color="#d9603b")),
               ("few_reads", dict(title="Too few reads", color="#b8b8b8")),
               ("no_reads", dict(title="No reads", color="#e2e2e2"))]


def rna(path, counts):
    """counts: list of (sample, {class: number of calls})."""
    write(path, "mexverify_rna", "RNA reads at the missing exons",
          "For each RNA sample, the missing-exon calls of its species by the share of junction reads that include the exon.",
          "bargraph", [(s, {k: c.get(k, 0) for k, _ in RNA_CLASSES}) for s, c in counts], RNA_CLASSES,
          dict(ylab="Missing-exon calls"))

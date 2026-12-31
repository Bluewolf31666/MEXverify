"""Draw the MEXverify 2.2 workflow figure (docs/mexverify_workflow_2.2.png).

Solid lines: what a run does by default. Dashed lines: optional, off by default.
Usage: python make_workflow_figure_2.2.py [output.png]
Needs matplotlib only.
"""
import os
import sys
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Circle, FancyArrowPatch, FancyBboxPatch

plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 8, 'savefig.bbox': 'standard'})
INK, INK2, GRAY, GRAY_L = '#191919', '#505050', '#6b6b6b', '#f3f3f3'
BLUE, BLUE_L = '#1b64be', '#dcebfd'
ORANGE, ORANGE_L = '#c9541a', '#fde3d8'
TEAL, TEAL_E, TEAL_L = '#0b7568', '#5fa096', '#f5faf9'
NAVY = '#143f7a'
MONO = 'DejaVu Sans Mono'
DASH = (0, (4, 2.5))
W, H, TOP = 7.2, 12.8, 0.3  # TOP: extra room above y = 0 for the heading and key
fig = plt.figure(figsize=(W, H + TOP))
ax = fig.add_axes([0, 0, 1, 1])
ax.set_xlim(0, W)
ax.set_ylim(H, -TOP)  # y runs downwards
ax.axis('off')


def frame(x, y, w, h, fc='white', ec=GRAY, dashed=False, lw=1.2, z=1):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle='round,pad=0,rounding_size=0.06', fc=fc, ec=ec, lw=lw,
                                ls=DASH if dashed else '-', zorder=z))


def text(x, y, s, size=8, color=INK2, bold=False, mono=False, ha='left', va='top'):
    ax.text(x, y, s, fontsize=size, color=color, fontweight='bold' if bold else 'normal', ha=ha, va=va, zorder=5,
            linespacing=1.3, **({'family': MONO} if mono else {}))


def box(x, y, w, h, title, body='', mono=False, tcolor=INK, tsize=8.5, **kw):
    frame(x, y, w, h, z=2, **kw)
    text(x + 0.1, y + 0.09, title, tsize, tcolor, True, mono)
    text(x + 0.1, y + 0.3, body)


def arrow(x0, y0, x1, y1, color=GRAY, dashed=False):
    ax.add_patch(FancyArrowPatch((x0, y0), (x1, y1), arrowstyle='-|>', mutation_scale=10, color=color, lw=1.3,
                                 ls=DASH if dashed else '-', shrinkA=0, shrinkB=0, zorder=4))


LX, LW, RX, RW = 0.15, 4.45, 4.95, 2.0  # left lane: suggest-species, discover, rna; right lane: the rest
IX, IW = LX + 0.13, LW - 0.26
cx, rc = LX + LW / 2, RX + RW / 2


def step(n, y, h, title, body=''):
    frame(IX, y, IW, h, z=2, fc=BLUE_L, ec=BLUE)
    ax.add_patch(Circle((IX + 0.2, y + 0.18), 0.105, fc=NAVY, ec='none', zorder=4))
    text(IX + 0.2, y + 0.172, str(n), 8, 'white', True, ha='center', va='center_baseline')
    text(IX + 0.38, y + 0.18, title, 8.5, INK, True, va='center')
    text(IX + 0.38, y + 0.33, body)


def option(y, flag, dx, body):
    frame(IX + 0.38, y, 3.48, 0.33, ec=BLUE, dashed=True, lw=1, z=3)
    text(IX + 0.47, y + 0.165, flag, 8, INK, True, True, va='center')
    text(IX + 0.38 + dx, y + 0.165, body, va='center')


# ---------- heading and key ----------
text(LX, 0.12 - TOP, 'MEXverify 2.2', 11, INK, True)
for x, dashed, s in ((3.75, False, 'default'), (4.95, True, 'optional (off by default)')):
    ax.plot([x, x + 0.36], [0.23 - TOP] * 2, color=INK, lw=1.4, ls=DASH if dashed else '-')
    text(x + 0.44, 0.23 - TOP, s, va='center')

for x, fc, ec, s in ((LX, BLUE_L, BLUE, 'commands and their steps'),
                     (2.2, TEAL_L, TEAL_E, 'extra columns, same verdicts'),
                     (4.95, ORANGE_L, ORANGE, 'made from the exons found')):
    ax.add_patch(plt.Rectangle((x, 0.18), 0.2, 0.14, fc=fc, ec=ec, lw=1.2))
    text(x + 0.28, 0.25, s, va='center')

# ---------- suggest-species: optional, before discover ----------
frame(LX, 0.5, LW, 0.55, fc='#f7faff', ec=BLUE, dashed=True)
text(LX + 0.1, 0.59, 'mexverify suggest-species', 9, BLUE, True, True)
text(LX + 2.15, 0.61, 'nearest annotated species')
text(LX + 0.1, 0.81, 'reads NCBI files that you downloaded')
arrow(cx, 1.05, cx, 1.4, BLUE, True)
text(cx + 0.09, 1.215, 'you choose and download', 8, BLUE, va='center')

# ---------- discover ----------
box(LX, 1.4, LW, 0.55, 'Genomes and gene models', 'several species: FASTA + GFF3 each (samples.tsv)')
arrow(cx, 1.95, cx, 2.17)
frame(LX, 2.17, LW, 5.72, ec='#9db9dc')
text(IX, 2.26, 'mexverify discover', 9, BLUE, True, True)
step(1, 2.54, 1.08, 'Group the genes (choose one)')
hw = (IW - 0.3) / 2
for x, t, s in ((IX + 0.1, '--hmm', 'gene families (profile HMMs)'),
                (IX + 0.2 + hw, '--all-genes', 'reciprocal best hits')):
    frame(x, 2.9, hw, 0.6, z=3, ec=BLUE, lw=1)
    text(x + 0.09, 2.98, t, 8, INK, True, True)
    text(x + 0.09, 3.21, s)
step(2, 3.76, 0.98, 'Find conserved short exons', '≤ 51 nt · same length · similar peptide · ≥ 3 species')
option(4.3, '--relaxed', 0.85, '≥ 2 species, and --max-len-diff 0.2')
step(3, 4.88, 1.52, 'Find gene models that lack one',
     'gap in the alignment to the best match in other species\n≥ 55% identity around the expected exon')
option(5.56, '--next-partners', 1.34, 'then the next-best species')
option(5.96, '--min-local-identity', 1.67, 'another limit than 55%')
step(4, 6.54, 1.22, 'Look for the exon in the genome',
     'AG–exon–GT in intron · in frame · no stop · similar peptide\n≤ 15 nt: splice-site score → high / low confidence')
option(7.29, '--max-len-diff', 1.18, 'also other lengths (exons ≥ 31 nt)')
for y in (3.62, 4.74, 6.4):
    arrow(cx, y, cx, y + 0.14)

# ---------- outputs of discover: models that were not judged ----------
DY, NY, NH = 7.89, 8.17, 0.68
for x, w, t, s in ((LX, 1.35, 'cannot_judge.tsv', 'too few species\nto compare'),
                   (LX + 1.7, 2.2, 'below_identity_limit.tsv', 'gene models under the limit;\ngenome checked, not a call')):
    arrow(x + w / 2, DY, x + w / 2, NY)
    box(x, NY, w, NH, t, s, True, ec=INK)

# ---------- outputs of discover: only missing_exon_in_genome calls are repaired ----------
OY, OH, HL = 9.07, 1.83, 0.4
MX, MW = LX + 1.7, LW - 1.7
arrow(MX + MW - 0.27, DY, MX + MW - 0.27, OY)
frame(MX, OY, MW, OH, ec=INK, z=2)
text(MX + 0.1, OY + 0.09, 'missing.tsv', 8.5, INK, True, True)
text(MX + MW - 0.1, OY + 0.1, 'one verdict per case', ha='right')
frame(MX + 0.08, OY + HL - 0.1, MW - 0.16, 0.2, fc=ORANGE_L, ec='none', z=3)
for i, s in enumerate(('missing_exon_in_genome', 'in_other_isoform', 'weak_match', 'not_found', 'no_intron_at_junction')):
    text(MX + 0.13, OY + HL + i * 0.195, s, 8, INK if i == 0 else INK2, i == 0, True, va='center')
ax.plot([MX + 0.1, MX + MW - 0.1], [OY + 1.35] * 2, color='#c4c4c4', lw=0.8, zorder=3)
text(MX + 0.13, OY + 1.49, 'support_grade', 8, INK, True, True, va='center')
text(MX + 1.18, OY + 1.49, 'other species with it', va='center')
text(MX + 0.13, OY + 1.68, 'strong ≥ 3  ·  weak 2  ·  single 1', va='center')
box(LX, OY, 1.35, 0.8, 'Repaired models', 'exon inserted:\nprotein, CDS, GFF3', ec=ORANGE)
arrow(MX + 0.08, OY + HL, LX + 1.35, OY + HL, ORANGE)

# ---------- pairs ----------
box(RX, 0.5, RW, 0.55, 'Two annotations', 'of one assembly (GFF3)')
arrow(rc, 1.05, rc, 1.27)
box(RX, 1.27, RW, 0.72, 'mexverify pairs', 'short exons in one that the\nother splices over', True, BLUE, 9, fc=BLUE_L, ec=BLUE)
arrow(rc, 1.99, rc, 2.21)
box(RX, 2.21, RW, 0.55, 'Table of skipped exons', 'one row per exon', ec=INK)

# ---------- optional columns (discover and pairs) ----------
EY, EH = 3.12, 1.65
frame(RX, EY, RW, EH, fc=TEAL_L, ec=TEAL_E, dashed=True, lw=1)
text(RX + 0.1, EY + 0.09, 'Optional evidence', 8.5, TEAL, True)
text(RX + 0.1, EY + 0.3, 'adds columns to both tables,\nverdicts stay the same')
for y, t, s in ((EY + 0.75, '--protein-effect', 'residues lost, frame changed?'), (EY + 1.18, '--relatives', 'exon in related species?')):
    text(RX + 0.1, y, t, 8, INK, True, True)
    text(RX + 0.1, y + 0.18, s)
arrow(rc, EY, rc, 2.76, TEAL_E, True)
GX = 4.715  # lines between the lanes: optional columns here, junction lists 0.12 further right
ax.plot([RX, GX, GX], [EY + EH / 2, EY + EH / 2, OY + 0.17], color=TEAL_E, lw=1.3, ls=DASH, zorder=1)
arrow(GX, OY + 0.17, MX + MW, OY + 0.17, TEAL_E)

# ---------- junction lists: optional files from the proposed exons of discover and the listed exons of pairs ----------
JY, JH, JX = 5.0, 1.17, 7.09
frame(RX, JY, RW, JH, fc='#fffaf7', ec=ORANGE, dashed=True, lw=1)
text(RX + 0.1, JY + 0.09, 'Junction lists', 8.5, INK, True)
text(RX + 0.1, JY + 0.29, 'for RNA-seq aligners')
for i, t in enumerate(('--star-junctions', '--hisat2-junctions', '--bed-junctions')):
    text(RX + 0.1, JY + 0.62 + i * 0.185, t, 8, INK, True, True, va='center')
ax.plot([MX + MW - 0.08, GX + 0.12, GX + 0.12], [OY + HL, OY + HL, JY + JH / 2], color=ORANGE, lw=1.3, ls=DASH, zorder=4)
arrow(GX + 0.12, JY + JH / 2, RX, JY + JH / 2, ORANGE)
ax.plot([RX + RW, JX, JX], [2.485, 2.485, JY + JH / 2], color=ORANGE, lw=1.3, ls=DASH, zorder=1)
arrow(JX, JY + JH / 2, RX + RW, JY + JH / 2, ORANGE)

# ---------- rna: a further command, optional ----------
RY, RH = 11.28, 1.4
arrow(MX + MW / 2, OY + OH, MX + MW / 2, RY, BLUE, True)
text(MX + MW / 2 + 0.09, (OY + OH + RY) / 2, 'optional step', 8, BLUE, va='center')
frame(LX, RY, LW, RH, fc='#f7faff', ec=BLUE, dashed=True)
text(IX, RY + 0.09, 'mexverify rna', 9, BLUE, True, True)
text(IX + 1.3, RY + 0.11, 'your splice-junction reads → one class per call')
rows = (('annotation_error', 'PSI ≥ 0.9 in every counted sample'),
        ('unannotated_alt_splicing_putative', 'PSI in between, or samples disagree'),
        ('review_low_inclusion', 'PSI ≤ 0.1 in every counted sample'), ('undetermined_rna', 'too few reads'),
        ('no_rna', 'no junction reads'))
for i, (k, s) in enumerate(rows):
    y = RY + 0.45 + i * 0.195
    text(IX, y, k, 7.5, INK, False, True, va='center')
    text(IX + 2.25, y, s, 7.5, va='center')

# ---------- grade-alignments: alignments that the user made; its table can be read by rna ----------
GY = 6.42
box(RX, GY, RW, 0.72, 'Your protein alignments', 'relatives → your genome,\nby miniprot or Spaln (GFF3)')
arrow(rc, GY + 0.72, rc, GY + 0.94)
frame(RX, GY + 0.94, RW, 0.9, fc=BLUE_L, ec=BLUE, z=2)
text(RX + 0.1, GY + 1.03, 'mexverify\ngrade-alignments', 9, BLUE, True, True)
text(RX + 0.1, GY + 1.41, 'grades short exons missing\nfrom your annotation')
arrow(rc, GY + 1.84, rc, GY + 2.06)
TY, TH = GY + 2.06, 1.24
frame(RX, TY, RW, TH, ec=INK, z=2)
text(RX + 0.1, TY + 0.09, 'Table of graded exons', 8.5, INK, True)
for i, (k, t) in enumerate((('strong', '≥ 3 relatives'), ('weak', '2 relatives'), ('single', '1 relative'),
                            ('cannot_judge', 'too few aligned'))):
    text(RX + 0.1, TY + 0.44 + i * 0.195, k, 7.5, INK, False, True, va='center')
    text(RX + 0.98, TY + 0.44 + i * 0.195, t, 7.5, va='center')
ax.plot([rc, rc], [TY + TH, RY + 0.2], color=BLUE, lw=1.3, ls=DASH, zorder=1)
ax.plot([rc, LX + LW + 0.12], [RY + 0.2] * 2, color=BLUE, lw=1.3, ls=DASH, zorder=1)
arrow(LX + LW + 0.12, RY + 0.2, LX + LW, RY + 0.2, BLUE)
text(rc + 0.09, (TY + TH + RY) / 2, 'optional step', 8, BLUE, va='center')

# ---------- locus ----------
text(RX, RY + 0.42, 'Separate command', 8, INK2)
box(RX, RY + 0.63, RW, RH - 0.63, 'mexverify locus', 'AP2/ERF genes, locus by\nlocus (Choi 2026)', True, INK, 9, fc=GRAY_L)

if __name__ == '__main__':
    here = os.path.dirname(os.path.abspath(__file__))
    out = sys.argv[1] if len(sys.argv) > 1 else os.path.join(here, 'mexverify_workflow_2.2.png')
    fig.savefig(out, dpi=300)
    print(out)

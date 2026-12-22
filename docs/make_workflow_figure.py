"""Draw the MEXverify workflow figure (docs/mexverify_workflow.png).

Usage: python make_workflow_figure.py [output.png]
Needs matplotlib only.
"""
import os
import sys
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, Rectangle, FancyArrowPatch, PathPatch
from matplotlib.path import Path

plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 8, 'svg.fonttype': 'none',
                     'pdf.fonttype': 42, 'savefig.bbox': 'standard'})
INK, INK2, GRID = '#191919', '#5f5f5f', '#e6e6e6'
BLUE, BLUE_L = '#1b64be', '#cce3fd'
ORANGE, ORANGE_L = '#e8692a', '#fde3d8'
TEAL, TEAL_L = '#0f8a7c', '#d3f0ec'
GRAYE, GRAYF = '#6b6b6b', '#f1f1f1'

W, H = 7.2, 10.45
UP = 0.75  # extra room above the verdict row
fig = plt.figure(figsize=(W, H))
ax = fig.add_axes([0, 0, 1, 1]); ax.set_xlim(0, W); ax.set_ylim(0, H); ax.axis('off')
MONO = 'DejaVu Sans Mono'
DASH = (0, (5, 3))


def box(x, y, w, h, title=None, body=None, fc=BLUE_L, ec=BLUE, ls='-', lw=1.3, tfs=8.5, bfs=7.5, pad=0.1, gap=0.07):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle='round,pad=0,rounding_size=0.06', fc=fc, ec=ec, ls=ls, lw=lw, zorder=2))
    ty = y + h - pad
    if title:
        ax.text(x + pad, ty, title, va='top', fontsize=tfs, fontweight='bold', color=INK, zorder=3)
        ty -= tfs / 72 * 1.25 + gap
    if body:
        ax.text(x + pad, ty, body, va='top', fontsize=bfs, color=INK2, zorder=3, linespacing=1.3)


def arrow(x0, y0, x1, y1, ls='-', col=GRAYE):
    ax.add_patch(FancyArrowPatch((x0, y0), (x1, y1), arrowstyle='-|>', mutation_scale=10, color=col, lw=1.3, ls=ls,
                                 shrinkA=0, shrinkB=0, zorder=1))


def line(xs, ys, ls='-', col=GRAYE):
    ax.plot(xs, ys, color=col, lw=1.3, ls=ls, zorder=1, solid_capstyle='butt')


# ---------- inputs ----------
ax.text(0.2, 9.6 + UP, 'Inputs (one row per species in samples.tsv)', fontsize=8, color=INK2, va='top')
iw, ig, iy, ih = 1.62, 0.12, 8.62 + UP, 0.7
for i, (t, b) in enumerate([('Family profile HMMs', 'e.g. plant TF set'), ('Genome', 'FASTA, one per species'),
                            ('Gene models', 'GFF3, one per species')]):
    box(0.2 + i * (iw + ig), iy, iw, ih, t, b, fc='white', ec=GRAYE, lw=1.1)

# ---------- discover ----------
fx0, fx1, fy0, fy1 = 0.2, 5.3, 5.12, 8.3 + UP
ax.add_patch(FancyBboxPatch((fx0, fy0), fx1 - fx0, fy1 - fy0, boxstyle='round,pad=0,rounding_size=0.08',
                            fc='none', ec='#b5b5b5', lw=1.0, zorder=0))
ax.text(fx0 + 0.12, fy1 - 0.07, 'mexverify discover', fontsize=8.5, fontweight='bold', family=MONO, color=BLUE, va='top')
steps = [('1  Find family members', 'hmmsearch on the primary-isoform protein of every gene model\n(other isoforms of each gene are kept for the check in step 4)'),
         ('2  Find conserved short exons', 'Internal coding exons ≤ 51 nt, same length and family, similar\nflanking peptide, kept when shared by ≥ 3 species'),
         ('3  Find members lacking a conserved exon', 'DIAMOND best partner in each other species, then local\nSmith–Waterman alignment around the exon: gap at the junction?'),
         ('4  Check the genome', 'Search the intron at the junction for an AG–exon–GT copy (GT–AG introns)\nthat continues the upstream reading frame with no stop codon and\nmatches the cluster peptide. Exon already in another isoform → in_other_isoform')]
sx, sw, sh, sg = 0.38, 4.74, 0.72, 0.11
ys = []
for i, (t, b) in enumerate(steps):
    h_ = sh + (0.28 if i == 3 else 0)
    y = (ys[-1] - sg if ys else fy1 - 0.4) - h_
    box(sx, y, sw, h_, t, b)
    if ys:
        arrow(sx + sw / 2, ys[-1], sx + sw / 2, y + h_)
    ys.append(y)

# ---------- locus (side lane) ----------
vx, vw, vy, vh = 5.5, 1.5, 6.1 + UP, 2.2
box(vx, vy, vw, vh, fc=GRAYF, ec=GRAYE, lw=1.1)
# locus output
voy = vy - 0.75
box(vx, voy, vw, 0.5, fc='white', ec=INK, lw=1.2)
ax.text(vx + 0.1, voy + 0.25, 'all_calls.tsv', fontsize=8, fontweight='bold', family=MONO, va='bottom')
ax.text(vx + 0.1, voy + 0.22, 'call per locus', fontsize=7, color=INK2, va='top')
arrow(vx + vw / 2, vy, vx + vw / 2, voy + 0.5)
ax.text(vx + 0.1, vy + vh - 0.1, 'mexverify locus', fontsize=8.5, fontweight='bold', family=MONO, color=INK, va='top')
ax.text(vx + 0.1, vy + vh - 0.4, 'Per-locus check,\nindependent of discover.\nCalls each locus with\nthe AP2 ruleset\n(Choi 2026)\n\nCalls:\nannotation error\nreal degeneration\nundetermined\nconsistent',
        fontsize=7.5, color=INK2, va='top', linespacing=1.3)
# input bus: every input feeds both discover and locus
# HMM set -> discover only; genome + gene models -> discover and locus (locus takes its HMM from the AP2 ruleset)
bus = iy - 0.1
arrow(0.2 + iw / 2, iy, 0.2 + iw / 2, fy1)
for i in (1, 2):
    line([0.2 + i * (iw + ig) + iw / 2] * 2, [iy, bus])
line([0.2 + (iw + ig) + iw / 2, vx + vw / 2], [bus, bus])
arrow(0.2 + 1.5 * (iw + ig) + iw / 2 - ig / 2, bus, 0.2 + 1.5 * (iw + ig) + iw / 2 - ig / 2, fy1)
arrow(vx + vw / 2, bus, vx + vw / 2, vy + vh)

# ---------- genome-level verdicts (five, as in discover.genome_check) ----------
gy, gh = 4.08, 0.62
gv = [('Exon found\nin genome', 'missing_exon_in_genome', ORANGE_L, ORANGE),
      ('Weak match\nin genome', 'weak_match', 'white', GRAYE),
      ('Exon in another\nisoform', 'in_other_isoform', 'white', GRAYE),
      ('Not found', 'not_found', 'white', GRAYE),
      ('No intron at\njunction', 'no_intron_at_junction', 'white', GRAYE)]
gg = 0.08
gw = (6.8 - 4 * gg) / 5
gx = [0.2 + i * (gw + gg) for i in range(5)]
bar = gy + gh + 0.38
line([sx + sw / 2, sx + sw / 2], [ys[-1], bar])
line([gx[0] + gw / 2, gx[4] + gw / 2], [bar, bar])
for i, (t, code, fc, ec) in enumerate(gv):
    box(gx[i], gy, gw, gh, fc=fc, ec=ec, lw=1.2)
    ax.text(gx[i] + gw / 2, gy + gh - 0.08, t, ha='center', va='top', fontsize=7.5, fontweight='bold', color=INK, linespacing=1.15)
    ax.text(gx[i] + gw / 2, gy + 0.06, code, ha='center', va='bottom', fontsize=6.3 if len(code) > 18 else 7, family=MONO, color=INK2)
    arrow(gx[i] + gw / 2, bar, gx[i] + gw / 2, gy + gh)

# ---------- outputs: repaired models only from missing_exon_in_genome; every verdict to missing.tsv ----------
oy, oh = 3.3, 0.5
ax.text(5.45, oy + oh / 2, 'Outputs', fontsize=7.5, color=INK2, va='center')
box(0.2, oy, 2.5, oh, fc='white', ec=ORANGE, lw=1.2)
ax.text(0.3, oy + oh / 2, 'Repaired models', fontsize=8, fontweight='bold', va='center')
ax.text(1.52, oy + oh / 2, 'protein, CDS\n(FASTA), GFF3', fontsize=7, color=INK2, va='center', linespacing=1.15)
box(2.8, oy, 2.5, oh, fc='white', ec=INK, lw=1.2)
ax.text(2.9, oy + oh / 2, 'missing.tsv', fontsize=8, fontweight='bold', family=MONO, va='center')
ax.text(4.05, oy + oh / 2, 'verdict for every\nmodel and exon', fontsize=7, color=INK2, va='center', linespacing=1.15)
xr = gx[0] + 0.3            # orange: exon found -> repaired
arrow(xr, gy, xr, oy + oh, col=ORANGE)
b2 = gy - 0.14
xb = gx[0] + gw - 0.3       # every verdict -> missing.tsv
line([xb, gx[4] + gw / 2], [b2, b2])
line([xb, xb], [gy, b2])
for i in range(1, 5):
    line([gx[i] + gw / 2] * 2, [gy, b2])
arrow(4.05, b2, 4.05, oy + oh)

# ---------- optional RNA layer ----------
rx0, rx1, ry0, ry1 = 0.2, 7.0, 0.08, 3.0
ax.add_patch(FancyBboxPatch((rx0, ry0), rx1 - rx0, ry1 - ry0, boxstyle='round,pad=0,rounding_size=0.08',
                            fc='#fbfbfb', ec=TEAL, lw=1.3, ls=DASH, zorder=0))
ax.text(rx0 + 0.12, ry1 - 0.08, 'mexverify rna', fontsize=8.5, fontweight='bold', family=MONO, color=TEAL, va='top')
ax.text(rx1 - 0.12, ry1 - 0.085, 'optional layer, does not change discover output',
        fontsize=7, color=INK2, va='top', ha='right')
px, py, pw, ph = 0.38, 1.8, 4.3, 0.95
box(px, py, pw, ph, fc=TEAL_L, ec=TEAL, lw=1.2, ls=DASH)
dy = py + 0.36
ex = [(0.5, 0.95), (1.32, 1.42), (1.8, 2.25)]
line([ex[0][0], ex[2][1]], [dy, dy], col='#9a9a9a')
for i, (a, b) in enumerate(ex):
    ax.add_patch(Rectangle((a, dy - 0.07), b - a, 0.14, fc=ORANGE if i == 1 else '#7d7d7d', ec='none', zorder=3))


def arcp(a, b, up, lab, col):
    h = 0.22 if up else -0.2
    e = 0.07 if up else -0.07
    pth = Path([(a, dy + e), ((a + b) / 2, dy + h * 1.8), (b, dy + e)], [1, 3, 3])
    ax.add_patch(PathPatch(pth, fc='none', ec=col, lw=1.1, zorder=3))
    if up:
        ax.text((a + b) / 2, dy + h + 0.02, lab, ha='center', va='bottom', fontsize=7, color=col, fontweight='bold')
    else:
        ax.text((a + b) / 2 + 0.22, dy - 0.095, lab, ha='center', va='center', fontsize=6.5, color=col, fontweight='bold')


arcp(0.95, 1.32, True, 'L', TEAL)
arcp(1.42, 1.8, True, 'R', TEAL)
arcp(0.95, 1.8, False, 'S', INK2)
ax.text(1.37, py + ph - 0.08, 'per sample', ha='center', va='top', fontsize=7, color=INK2)
ax.text(2.45, py + ph - 0.1, 'PSI = 2·min(L, R) / (2·min(L, R) + S)', fontsize=8, fontweight='bold', color=INK, va='top')
ax.text(2.45, py + ph - 0.38, 'A sample counts with ≥ 10\ninformative junction reads\nPSI with 95% Wilson interval',
        fontsize=7, color=INK2, va='top', linespacing=1.3)
jx, jw = 4.9, 1.95
box(jx, py, jw, ph, 'Junction files (user)', 'BAM, STAR SJ.out.tab or\n4-column TSV, plus a sample\nlist with cultivar match',
    fc='white', ec=TEAL, lw=1.1, ls=DASH, tfs=8, bfs=7, gap=0.04)
arrow(jx, py + ph / 2, px + pw, py + ph / 2, col=TEAL)
arrow(3.2, oy, 3.2, py + ph, ls=(0, (4, 2)), col=TEAL)
ax.text(rx1 - 0.1, py - 0.07, 'Read download and alignment: outside the tool (example Colab notebook)', fontsize=7,
        color=INK2, va='top', ha='right', style='italic')
cy, ch = 0.63, 0.8
cl = [('Annotation\nerror', 'every counted sample\nPSI ≥ 0.9', ORANGE_L, ORANGE, '-'),
      ('Unannotated alt.\nsplicing (putative)', 'any counted sample\n0.1 < PSI < 0.9', TEAL_L, TEAL, '-'),
      ('Low inclusion\n(review)', 'every counted\nsample PSI ≤ 0.1', GRAYF, GRAYE, '-'),
      ('Undetermined\n(too few reads)', 'reads present, no\nsample with ≥ 10', 'white', GRAYE, '--'),
      ('No RNA', 'no junction reads', 'white', '#a0a0a0', '--')]
cw, cg = 1.25, 0.08
cxs = [0.38 + i * (cw + cg) for i in range(5)]
cb = cy + ch + 0.13
line([px + pw / 2] * 2, [py, cb], col=TEAL)
line([cxs[0] + cw / 2, cxs[4] + cw / 2], [cb, cb], col=TEAL)
for i, (t, b, fc, ec, ls) in enumerate(cl):
    arrow(cxs[i] + cw / 2, cb, cxs[i] + cw / 2, cy + ch, col=TEAL)
    box(cxs[i], cy, cw, ch, fc=fc, ec=ec, lw=1.2, ls=ls)
    ax.text(cxs[i] + cw / 2, cy + ch - 0.07, t, ha='center', va='top', fontsize=7.5, fontweight='bold', color=INK, linespacing=1.15)
    ax.text(cxs[i] + cw / 2, cy + 0.07, b, ha='center', va='bottom', fontsize=7, color=INK2, linespacing=1.2)
ax.text(0.38, 0.5, 'Flags on any call\n'
        'borderline: a counted sample with skip reads whose 95% interval contains 0.9\n'
        'cultivar note: counted samples from another cultivar (all or some)',
        fontsize=7, color=INK2, va='top', linespacing=1.3)


if __name__ == '__main__':
    out = sys.argv[1] if len(sys.argv) > 1 else os.path.join(os.path.dirname(os.path.abspath(__file__)), 'mexverify_workflow.png')
    fig.savefig(out, dpi=300, bbox_inches='tight', pad_inches=0.06)
    print(out)

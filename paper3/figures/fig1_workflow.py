"""Fig. 1. What a candidate exon is, how it is counted and how it is classified. The runs in panel d are made-up examples, not results."""
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, FancyBboxPatch
from style import *
use()
C = pd.read_csv(DATA / 'main/candidate_counts_by_species.csv').groupby('group')[['candidate_short_raw', 'candidate_short_usable', 'candidate_short_sampled']].sum()
C.columns = ['raw', 'usable', 'sampled']
SHORT, FLANK = '#E0A526', '#8A8F98'
fig = plt.figure(figsize=(7.2, 5.5))
def panel(x, y, w, h, xl, yl):
    a = fig.add_axes([x, y, w, h]); a.set_xlim(0, xl); a.set_ylim(yl, 0); a.axis('off'); return a
def ex(a, x, y, w, c, h=.5): a.add_patch(Rectangle((x, y - h / 2), w, h, fc=c, ec=DARK, lw=.7, zorder=3))
def line(a, x0, x1, y, **k): a.plot([x0, x1], [y, y], color=DARK, lw=k.pop('lw', 1), zorder=1, **k)
T = dict(fontsize=8, va='center')

# a: definition of a candidate
a = panel(.02, .60, .44, .345, 10, 5.4)
for y, name in ((1.05, 'RefSeq'), (2.55, 'Community')):
    a.text(0, y, name, **T); ex(a, 2.6, y, 2.1, FLANK); ex(a, 7.7, y, 2.1, FLANK)
line(a, 4.7, 7.7, 1.05); ex(a, 5.95, 1.05, .5, SHORT)
a.plot([4.7, 6.2, 7.7], [2.55, 2.12, 2.55], color=DARK, lw=1)
a.text(6.2, .42, 'exon of 51 nt or less', ha='center', **T)
a.text(6.2, 2.72, 'exon skipped', ha='center', **T)
a.text(0, 4.3, 'Candidate: no RefSeq coding sequence (CDS) joins\nthe two flanks, no community model has the exon,\nand at least one community intron joins the flanks.', fontsize=8, va='center', linespacing=1.35)

# b: junction sequences
b = panel(.53, .60, .455, .345, 10, 5.4)
for y, k, l, r, t in ((.75, 'L', FLANK, SHORT, 'upstream exon to short exon'), (1.75, 'R', SHORT, FLANK, 'short exon to downstream exon'), (2.75, 'S', FLANK, FLANK, 'upstream exon to downstream exon')):
    b.text(0, y, k, fontsize=9, style='italic', va='center'); ex(b, .6, y, 1.5, l, .46); ex(b, 2.1, y, 1.5, r, .46); b.text(3.95, y, t, **T)
b.text(1.35, 3.3, '16 nt', ha='center', **T); b.text(2.85, 3.3, '16 nt', ha='center', **T)
b.text(0, 4.2, r'PSI = 2·min($L$, $R$) / [2·min($L$, $R$) + $S$]', fontsize=9, va='center')
b.text(0, 4.95, r'Run is informative if 2·min($L$, $R$) + $S$ is at least 10', **T)

# c: flow with counts
c = panel(.02, .035, .40, .49, 10, 10)
c.text(6.45, .35, 'Plants', color=PLANT, ha='center', **T); c.text(8.75, .35, 'Animals', color=ANIMAL, ha='center', **T)
rows = [('Species, two annotations\nof one assembly each', '12', '12'),
        ('Candidate exons'     , *(f'{C.raw[g]:,}' for g in ('plant', 'animal'))),
        ('Junction sequences\nuniquely assignable', *(f'{C.usable[g]:,}' for g in ('plant', 'animal'))),
        ('Sampled: one per gene,\nup to 100 per species', *(f'{C.sampled[g]:,}' for g in ('plant', 'animal'))),
        ('Junction reads counted\nin RNA-seq runs', '10 per species', '')]
for i, (t, p, q) in enumerate(rows):
    y = 1.65 + 1.9 * i
    c.add_patch(FancyBboxPatch((.05, y - .62), 9.85, 1.24, boxstyle='round,pad=0,rounding_size=.18', fc='#F6F6F4', ec='#BDBDBD', lw=.8))
    c.text(.35, y, t, linespacing=1.2, **T)
    if q: c.text(6.45, y, p, color=PLANT, ha='center', va='center', fontsize=9); c.text(8.75, y, q, color=ANIMAL, ha='center', va='center', fontsize=9)
    else: c.text(7.6, y, p, ha='center', va='center', fontsize=9)
    if i < 4: c.annotate('', (3, y + 1.27), (3, y + .63), arrowprops=dict(arrowstyle='-|>', color=GREY, lw=.9, shrinkA=0, shrinkB=0, mutation_scale=8))

# d: classes, with made-up example runs
d = fig.add_axes([.715, .125, .215, .36])
d.axvspan(.9, 1.04, color='#E9E9E6', lw=0); d.axvspan(-.04, .1, color='#E9E9E6', lw=0)
EX = [[.93, .95, .96, .97, .985, 1, 1], [.22, .45, .63, .8, .95, 1], [0, 0, .02, .05, .07]]
OFF = [0, .13, -.13]
for i, v in enumerate(EX): d.scatter(v, [i + OFF[j % 3] for j in range(len(v))], s=15, color=DARK, lw=0, zorder=3, clip_on=False)
d.text(.5, 3, 'no informative run', ha='center', color=GREY, **T); d.text(.5, 4, 'no read in any run', ha='center', color=GREY, **T)
d.axhline(2.5, color=GREY, lw=.8, ls=(0, (4, 3)))
d.set_xlim(-.04, 1.04); d.set_ylim(4.5, -.5); d.set_xticks([0, .1, .5, .9, 1], ['0', '0.1', '0.5', '0.9', '1']); d.tick_params(axis='y', length=0)
d.set_yticks(range(5), ['Annotation error', 'Putative alternative\nsplicing', 'Low inclusion', 'Too few reads', 'No junction reads'], fontsize=8, linespacing=1.15)
d.set_xlabel('PSI in each informative run\n(example values)')
d.annotate('', (1.10, -.4), (1.10, 2.4), xycoords='data', arrowprops=dict(arrowstyle='-', color=GREY, lw=1), annotation_clip=False)
d.text(1.14, 1, 'classified', rotation=270, color=GREY, ha='left', **T)
for x, y, s in ((.012, .99, 'a'), (.515, .99, 'b'), (.012, .555, 'c'), (.515, .555, 'd')): letter(fig, x, y, s)
save(fig, 'fig1_workflow')

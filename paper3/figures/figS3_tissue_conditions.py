"""Fig. S3. The tissue effect of Fig. 6a under other conditions."""
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from style import *
use()
D = DATA / 'tissue/results'
R = pd.read_csv(D / 'equal_reads.csv'); R = R[R.length == '1-51']
B = pd.read_csv(D / 'brain_excluded_and_split.csv'); B = B[B.tissues == 'without brain'].set_index('species').tissue_effect
SP = TISSUE
ROWS = [('10%', 'Main analysis'), ('original read length', 'Original read length'), ('R1 only', 'One read per fragment'), ('min 5 reads', 'At least five reads'),
        ('equal usable reads', 'Equal usable reads'), ('curated only', 'Curated transcripts only\n(6 species)'), (None, 'Without brain\n(animals only)'), ('major', 'Major isoform only')]
fig = plt.figure(figsize=(7.2, 4.1))
a1 = fig.add_axes([.215, .15, .385, .82]); a2 = fig.add_axes([.62, .15, .16, .82])
for i, (k, _) in enumerate(ROWS):
    v = B if k is None else R[(R.rule == k) & (R.N_M == 24)].set_index('species').tissue_effect
    v = 100 * v.dropna(); assert ((v > -.3) & (v < 3) | (v > 6.8) & (v < 12)).all()
    for g, keys in enumerate((list(SP)[:4], list(SP)[4:])):
        for j, s in enumerate(keys):
            if s in v: (a1 if v[s] < 3 else a2).plot(v[s], i + (j - 1.5) * .17, SP[s][1], color=SP[s][2], ms=MSIZE.get(SP[s][1], 5), mew=0, zorder=3)
for a in (a1, a2):
    a.set_ylim(len(ROWS) - .4, -.6); a.grid(axis='x', color=FAINT, lw=.6); a.set_axisbelow(True); a.tick_params(axis='y', length=0)
    for i in range(len(ROWS) - 1): a.axhline(i + .5, color=FAINT, lw=.6, zorder=0)
a1.set_xlim(-.3, 3); a1.set_xticks([0, 1, 2, 3]); a2.set_xlim(6.8, 12); a2.set_xticks([8, 10, 12]); a2.spines['left'].set_visible(False)
a1.set_yticks(range(len(ROWS)), [n for _, n in ROWS], fontsize=8); a2.set_yticks([])
a1.text(0, 6, 'n/a', color=PLANT, fontsize=7.5, ha='center', va='center', bbox=dict(fc='white', ec='none', pad=1), zorder=4)
a1.axvline(0, color=GREY, lw=.9, ls=(0, (4, 3)), zorder=1)
for a, x in ((a1, 1), (a2, 0)): a.plot([x], [0], marker=[(-.5, -1), (.5, 1)], ms=7, color=DARK, mew=.9, ls='', transform=a.transAxes, clip_on=False)
fig.text(.4975, .045, 'Extra exons missed by skipping, one tissue vs several (percentage points)', ha='center', va='center', fontsize=9)
hs = [Line2D([], [], marker=m, color=col, ls='', ms=MSIZE.get(m, 5), mew=0, label=n) for n, m, col in TISSUE.values()]
for k, (t, y) in enumerate((('Animals', .97), ('Plants', .70))):
    g = fig.legend(handles=hs[4 * k:4 * k + 4], loc='upper left', bbox_to_anchor=(.795, y), title=t, title_fontsize=9, alignment='left', handletextpad=.2, borderpad=.1); g.get_title().set_color((ANIMAL, PLANT)[k])
save(fig, 'figS3_tissue_conditions')

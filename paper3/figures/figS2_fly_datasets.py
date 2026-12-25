"""Fig. S2. The D. melanogaster result of Fig. 6a in three data sets."""
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from style import *
use()
D = pd.read_csv(DATA / 'tissue/results/fly_datasets_supplement.csv'); D = D[D.use == 'plot']; assert len(D) == 6
fig = plt.figure(figsize=(7.2, 2.7)); a = fig.add_axes([.34, .20, .635, .64])
labels = []
for i, (name, g) in enumerate(D.groupby('dataset', sort=False)):
    lib = g.library_type.iloc[0].replace('(A)+', '(A)'); lib = 'library type unknown' if lib == 'unknown' else lib
    labels.append((name, f'{g.neural_tissue.iloc[0]}, {g.replicates_per_tissue.iloc[0]} replicates, {lib}'))
    for _, v in g.iterrows():
        full = v.tissues == 'all six'
        a.errorbar(100 * v.tissue_effect, i + (-.16 if full else .16), xerr=[[100 * (v.tissue_effect - v.tissue_effect_lo)], [100 * (v.tissue_effect_hi - v.tissue_effect)]],
                   fmt='o' if full else 'D', color=ANIMAL, mfc=ANIMAL if full else 'white', mec=ANIMAL, ms=5.2 if full else 4.6, lw=1.2, capsize=2, zorder=3)
a.axvline(0, color=GREY, lw=.9, ls=(0, (4, 3)), zorder=1); a.set_xlim(-.8, 13.6); a.set_xticks(range(0, 13, 2)); a.set_ylim(2.55, -.55); a.set_yticks([])
for i, (n, sub) in enumerate(labels):
    a.text(-.02, i - .14, n, transform=a.get_yaxis_transform(), ha='right', va='center', fontsize=9); a.text(-.02, i + .16, sub, transform=a.get_yaxis_transform(), ha='right', va='center', fontsize=7.5, color=GREY)
a.grid(axis='x', color=FAINT, lw=.6); a.set_axisbelow(True); a.set_xlabel('Extra exons missed by skipping, one tissue vs several (percentage points)')
h = lambda m, f: Line2D([], [], marker=m, ls='', color=DARK, mfc=f, mec=DARK, ms=5)
a.legend([h('o', DARK), h('D', 'white')], ['All six tissues', 'Without brain or head'], loc='lower left', bbox_to_anchor=(-.01, 1.0), ncol=2, handletextpad=.3, borderpad=.1)
save(fig, 'figS2_fly_datasets')

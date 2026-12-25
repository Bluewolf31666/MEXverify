"""Fig. 6. Short exons missed with RNA from one tissue or from several, at the same number of fragments (a, b) and at other depths (c)."""
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.legend_handler import HandlerTuple
from matplotlib.patches import ConnectionPatch
from style import *
use()
D = DATA / 'tissue/results'
R = pd.read_csv(D / 'equal_reads.csv'); R = R[(R.rule == '10%') & (R.N_M == 24) & (R.length == '1-51')].set_index('species')
B = pd.read_csv(D / 'brain_excluded_and_split.csv'); B = B[B.tissues == 'without brain'].set_index('species')
SP = [(k, v[0]) for k, v in TISSUE.items()]
Z = pd.read_csv(DATA / 'tissue/results/depth_intervals.csv')
fig = plt.figure(figsize=(7.2, 6.4)); a = fig.add_axes([.165, .529, .40, .37]); b = fig.add_axes([.625, .529, .355, .37]); c = fig.add_axes([.165, .075, .335, .325]); d = fig.add_axes([.575, .075, .305, .325])
def pt(ax, v, k, y, m, col, fill, ms=5.2, cap=2):
    lo, hi = v[k] - v[k + '_lo'], v[k + '_hi'] - v[k]; assert lo >= 0 and hi >= 0
    ax.errorbar(100 * v[k], y, xerr=[[100 * lo], [100 * hi]], fmt=m, color=col, mfc=fill, mec=col, ms=ms, lw=1.2, capsize=cap, zorder=3)
ys = [0, 1, 2, 3, 4.7, 5.7, 6.7, 7.7]
for i, (s, _) in enumerate(SP):
    g = 'animal' if i < 4 else 'plant'; v = R.loc[s]
    pt(a, v, 'tissue_effect', ys[i] - .18 * (i < 4), MARK[g], COL[g], COL[g])
    if i < 4: pt(a, B.loc[s], 'tissue_effect', ys[i] + .21, 'D', COL[g], 'white', 4.6)
    b.plot([100 * v.miss_multi, 100 * v.miss_one], [ys[i]] * 2, color='#BBBBBB', lw=1.5, zorder=1)
    pt(b, v, 'miss_one', ys[i], MARK[g], COL[g], COL[g], cap=0); pt(b, v, 'miss_multi', ys[i], MARK[g], COL[g], 'white', cap=0)
for x in (a, b): x.set_ylim(8.3, -.7); x.grid(axis='x', color=FAINT, lw=.6); x.set_axisbelow(True); x.tick_params(axis='y', length=0)
a.set_yticks(ys, [n for _, n in SP]); b.set_yticks([])
a.axvline(0, color=GREY, lw=.9, ls=(0, (4, 3)), zorder=1); a.set_xlim(-.8, 13.6); a.set_xticks(range(0, 13, 2)); b.set_xlim(0, 65); b.set_xticks(range(0, 61, 10))
a.set_xlabel('Extra exons missed by skipping, one tissue vs several\n(percentage points, of exons with evidence in both)'); b.set_xlabel('Exons missed in total\n(% of all reference exons)')
a.text(13.4, .9, 'Animals', color=ANIMAL, ha='right', va='center'); a.text(13.4, 6.2, 'Plants', color=PLANT, ha='right', va='center')
h = lambda m, f: Line2D([], [], marker=m, ls='', color=DARK, mfc=f, mec=DARK, ms=5)
kw = dict(loc='lower left', bbox_to_anchor=(-.02, 1.0), handletextpad=.5, borderpad=.1, handler_map={tuple: HandlerTuple(ndivide=None, pad=.3)}, handlelength=1.8)
a.legend([(h('o', DARK), h('s', DARK)), h('D', 'white')], ['All six tissues', 'Without brain (animals only)'], **kw)
b.legend([(h('o', DARK), h('s', DARK)), (h('o', 'white'), h('s', 'white'))], ['24M fragments from one tissue', '4M from each of six tissues'], **kw)
def curve(ax, s, i):
    _, m, col = TISSUE[s]; p = i > 3; m = 's' if p else m        # the four plants share one marker and are labelled as a group
    v = Z[Z.species == s].sort_values('N_M'); x = v.N_M * 2 ** ((i % 4 - 1.5) * .07)
    ax.errorbar(x, 100 * v.tissue_effect, yerr=[100 * (v.tissue_effect - v.tissue_effect_lo), 100 * (v.tissue_effect_hi - v.tissue_effect)], fmt='-' + m, color=col,
                ms=3 if p else 5, mew=0, lw=.7 if p else 1.2, elinewidth=.7 if p else .9, zorder=2 if p else 3)
for i, (s, _) in enumerate(SP):
    curve(c, s, i)
    if s != 'fly': curve(d, s, i)
for x in (c, d):
    x.set_xscale('log'); x.set_xticks([3, 6, 12, 24, 48], ['3', '6', '12', '24', '48']); x.minorticks_off(); x.set_xlim(2.5, 58); x.tick_params(axis='y', labelsize=7.5)
    x.axhline(0, color=GREY, lw=.9, ls=(0, (4, 3)), zorder=1); x.grid(axis='y', color=FAINT, lw=.6); x.set_axisbelow(True); x.set_xlabel('Total fragments (millions, log scale)')
LO, HI = -.4, 3
c.set_ylim(-1.7, 13.6); c.set_yticks(range(0, 13, 2)); d.set_ylim(LO, HI); d.set_yticks([0, 1, 2, 3]); c.set_ylabel('Extra exons missed by skipping\n(percentage points)')
c.axhspan(LO, HI, color='#F0EFEA', lw=0, zorder=0)
for y, e in ((LO, 0), (HI, 1)): fig.add_artist(ConnectionPatch((1, y), (0, e), c.get_yaxis_transform(), d.transAxes, color='#B5B5B5', lw=.8))
c.text(21.5, 10.2, TISSUE['fly'][0], color=ANIMAL, ha='right', va='center', fontsize=8)
c.text(56, 3.65, 'Vertebrates', color=ANIMAL, ha='right', va='center', fontsize=8); c.text(56, -1.0, 'Plants', color=PLANT, ha='right', va='center', fontsize=8)
for s, x, y, h in (('chicken', 53, 2.45, 'left'), ('human', 53, 2.05, 'left'), ('zebrafish', 27.5, 1.33, 'left')): d.text(x, y, TISSUE[s][0], color=ANIMAL, ha=h, va='center', fontsize=8)
d.text(2.75, 2.72, TISSUE['fly'][0] + '\nnot shown here', color=GREY, ha='left', va='center', fontsize=8)
d.text(53, .3, 'Plants\n(4 species)', color=PLANT, ha='left', va='center', fontsize=8)
letter(fig, .012, .988, 'a'); letter(fig, .60, .988, 'b'); letter(fig, .012, .428, 'c')
save(fig, 'fig6_tissues')

"""Fig. 8. RNA support for the exons that MEXverify proposes (post hoc). a, groups and controls; b, the threshold; c, species;
d, inclusion of the supported exons that are absent from the RefSeq release used."""
import numpy as np, pandas as pd
import matplotlib.pyplot as plt
from matplotlib.legend_handler import HandlerTuple
from style import *
use()
R = DATA / 'mexverify-rna'
S, T, B = (pd.read_csv(R / f'{f}.csv').set_index('group') for f in ('summary', 'sensitivity', 'by_species'))
P = pd.read_csv(R / 'not_in_refseq_confirmed_64.csv')
NEW = '#6A4C93'                                    # proposals absent from RefSeq (not a kingdom colour)
fig = plt.figure(figsize=(7.2, 6.3))
a = fig.add_axes([.285, .635, .235, .295]); b = fig.add_axes([.735, .635, .15, .295])
c = fig.add_axes([.165, .085, .30, .42]); d = fig.add_axes([.655, .085, .32, .36])

# a: one row per group; thick = Wilson interval, thin = species resampled
ROW = [(S, 'known exons (in both annotations)', 'Exons in both annotations\n(positive control)', GREY, 'D', 0),
       (S, 'exact', 'Proposals, same coding\nexon in RefSeq', DARK, 'o', 1.1), (T, 'exact|without hamster', 'without C. griseus', DARK, 'o', 1.85),
       (S, 'intron', 'Proposals absent\nfrom RefSeq', NEW, 'o', 2.95), (T, 'intron|without hamster', 'without C. griseus', NEW, 'o', 3.7),
       (S, 'decoys', 'Random AG\u2013GT sites in the\nsame introns (negative control)', GREY, 'D', 4.8)]
for q, g, t, col, m, y in ROW:
    r = q.loc[g]; sub = 'without' in t
    a.plot([r.boot_lo, r.boot_hi], [y, y], color=col, lw=.9, zorder=2); a.plot([r.wilson_lo, r.wilson_hi], [y, y], color=pale(col, .45), lw=3, solid_capstyle='butt', zorder=2)
    a.plot(r.pct, y, m, ms=4.6 if sub else 6, mfc='white' if sub else col, mec=col, mew=1.2, zorder=3, clip_on=False)
    a.text(-6, y, t.replace('C. griseus', '$\\it{C. griseus}$'), fontsize=7.5 if sub else 8, color=col if col != GREY else DARK, ha='right', va='center', linespacing=1.1)
    a.text(107, y, f'{r.confirmed:,.0f}/{r.evaluable:,.0f}', fontsize=7.5, va='center'); print(g, r.confirmed, r.evaluable, r.pct, r.boot_lo, r.boot_hi)
a.set(xlim=(0, 100), ylim=(5.3, -.5), yticks=[], xticks=[0, 25, 50, 75, 100], xlabel='Supported by RNA (%)')
a.grid(axis='x', color=FAINT, lw=.6); a.set_axisbelow(True)

a.plot([], [], color=GREY, lw=.9, label='95%, species resampled'); a.plot([], [], color=pale(GREY, .45), lw=3, label='95%, exons independent (Wilson)')
a.legend(loc='lower left', bbox_to_anchor=(-.02, 1.0), handlelength=1.5, borderpad=0, labelspacing=.2)

# b: number of runs with both junctions
for g, t, col, m, dy in (('exact', 'Same exon\nin RefSeq', DARK, 'o', 0), ('intron', 'Absent\nfrom RefSeq', NEW, 'o', 0), ('decoys', 'Random\nsites', GREY, 'D', 2)):
    v = [T.loc[f'{g}|{k}', 'pct'] for k in ('>=2 samples', 'primary', '>=5 samples')]; print(g, v)
    b.plot([2, 3, 5], v, color=col, lw=1.3, marker=m, ms=5, clip_on=False); b.text(5.3, v[-1] + dy, t, fontsize=8, color=col, va='center', linespacing=1.05)
b.axvline(3, color=GREY, lw=.8, ls=(0, (4, 3)), zorder=0); b.text(3, 102, 'rule used', fontsize=7.5, color=GREY, ha='center', va='bottom')
b.set(xlim=(1.7, 5.15), ylim=(0, 100), xticks=[2, 3, 5], yticks=[0, 25, 50, 75, 100], ylabel='Supported by RNA (%)', xlabel='Runs required, with\nreads on both junctions'); b.tick_params(axis='y', labelsize=7.5)
b.grid(axis='y', color=FAINT, lw=.6); b.set_axisbelow(True)

# c: species, exons absent from RefSeq
q = B[B.index.str.startswith('intron|') & (B.evaluable > 0)].sort_values(['evaluable', 'confirmed'], ascending=False); print(len(q), q.confirmed.sum(), q.evaluable.sum())
for y, (g, r) in enumerate(q.iterrows()):
    w = g.split('|')[1].split(); k = r.kingdom
    c.barh(y, r.confirmed, color=COL[k], height=.68); c.barh(y, r.evaluable - r.confirmed, left=r.confirmed, color=LIGHT[k], height=.68)
    c.text(-1, y, f'{w[0][0]}. {w[1]}', style='italic', fontsize=7.5, color=COL[k], ha='right', va='center'); c.text(r.evaluable + 1, y, f'{r.confirmed:.0f}/{r.evaluable:.0f}', fontsize=7.5, va='center')
c.set(xlim=(0, 50), ylim=(len(q) - .4, -.6), yticks=[], xlabel='Proposals absent from RefSeq (number)')
K = plt.Rectangle
c.legend([K((0, 0), 1, 1, fc=ANIMAL), K((0, 0), 1, 1, fc=PLANT), (K((0, 0), 1, 1, fc=ANIMAL), K((0, 0), 1, 1, fc=PLANT)), (K((0, 0), 1, 1, fc=ANIMAL_LIGHT), K((0, 0), 1, 1, fc=PLANT_LIGHT))],
         ['Animal', 'Plant', 'Supported by RNA', 'Not supported'], loc='lower right', handlelength=1.8, handleheight=.9, borderpad=0, handler_map={tuple: HandlerTuple(ndivide=None, pad=0)})

# d: pooled PSI of the 64
E = np.linspace(0, 1, 11); al = P.inclusion == 'always'
J = pd.read_csv(R / 'junction_counts_proposals.tsv.gz', sep='\t').merge(P[['species', 'id']], on=['species', 'id'])   # informative runs only, as in the classes
J['m'] = J[['L', 'R']].min(axis=1); J = J[2 * J.m + J.S >= 10]; J = J.groupby(['species', 'id'])[['m', 'S']].sum()
P['psi'] = P.set_index(['species', 'id']).index.map(2 * J.m / (2 * J.m + J.S)); assert P.psi.notna().all() and (P.psi[al] >= .9).all(); print(P.inclusion.value_counts().to_dict(), np.histogram(P.psi, E)[0], P.psi[al].min())
d.hist([P.psi[al], P.psi[~al]], E, stacked=True, color=[NEW, '#CDBFE0'], edgecolor='white', lw=.8,
       label=[f'PSI \u2265 0.9 in every informative run ({al.sum()})', f'Other ({(~al).sum()})'])
d.set(xlim=(0, 1), xticks=[0, .25, .5, .75, 1], xlabel='PSI, informative runs pooled', ylabel='Supported exons\nabsent from RefSeq'); d.tick_params(axis='y', labelsize=7.5)
h, l = d.get_legend_handles_labels(); d.legend(h, l, loc='lower left', bbox_to_anchor=(0, 1.0), handlelength=1, handleheight=.9, borderpad=0)
for x, y, s in ((.005, .998, 'a'), (.60, .998, 'b'), (.005, .535, 'c'), (.545, .535, 'd')): letter(fig, x, y, s)
save(fig, 'fig8_proposals_rna')

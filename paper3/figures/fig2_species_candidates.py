"""Fig. 2. The 24 species and their candidate exons.
The tree shows branching order only. It is written by hand in TREE below from published phylogenies (see README.md), not computed from these data."""
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
from style import *
use()
D = pd.read_csv(DATA / 'main/candidate_counts_by_species.csv').set_index('species')
L = pd.read_csv(DATA / 'main/stats-plan/lineages.csv')
R = D[['candidate_short_raw', 'candidate_short_usable', 'candidate_short_sampled']].set_axis(['raw', 'usable', 'sampled'], axis=1)
ROSID = (('Glycine max', 'Prunus persica', 'Cucumis sativus', 'Juglans regia'), 'Raphanus sativus')
TREE = {'plant': ((((ROSID, 'Vitis vinifera'), ('Daucus carota subsp. sativus', 'Lactuca serriola')), 'Papaver somniferum'), ('Sorghum bicolor', 'Zingiber officinale')),
        'animal': (((((('Cricetulus griseus', 'Tupaia belangeri chinensis'), ('Struthio camelus', 'Caretta caretta')), 'Xenopus tropicalis'), ('Perca fluviatilis', 'Silurus meridionalis'))),
                   ((('Hermetia illucens', 'Photinus pyralis'), 'Homarus americanus'), ('Mizuhopecten yessoensis', 'Pomacea canaliculata')))}
TREE['plant'] = (TREE['plant'], 'Amborella trichopoda')
BR = [('Rosids', 6), ('Asterids', 2), ('Ranunculales', 1), ('Monocots', 2), ('Amborellales', 1), ('Mammals', 2), ('Sauropsids', 2), ('Amphibians', 1), ('Ray-finned fishes', 2), ('Arthropods', 3), ('Molluscs', 2)]
fig = plt.figure(figsize=(7.2, 6.4)); Y0, HT = .088, .79
t = fig.add_axes([.015, Y0, .10, HT]); b = fig.add_axes([.475, Y0, .165, HT]); c = fig.add_axes([.69, Y0, .075, HT]); d = fig.add_axes([.80, Y0, .148, HT])
pos, y = {}, 0.
def leaves(n): return [n] if isinstance(n, str) else [q for k in n for q in leaves(k)]
def height(n): return 0 if isinstance(n, str) else 1 + max(map(height, n))
def draw(n, col, top):
    if isinstance(n, str): return 0., pos[n]
    k = [draw(q, col, top) for q in n]; x = -height(n) / top; ys = [q[1] for q in k]
    for q in k: t.plot([x, q[0]], [q[1]] * 2, color=col, lw=1.1, solid_capstyle='projecting')
    t.plot([x, x], [min(ys), max(ys)], color=col, lw=1.1, solid_capstyle='projecting'); return x, (min(ys) + max(ys)) / 2
for g in ('plant', 'animal'):
    for s in leaves(TREE[g]): pos[s] = y; y += 1
    x, yy = draw(TREE[g], COL[g], 7); t.plot([x - .06, x], [yy, yy], color=COL[g], lw=1.1); y += 1.3
assert sorted(pos) == sorted(D.index) and list(D.group[[s for s in pos]]) == ['plant'] * 12 + ['animal'] * 12
sp = list(pos); yy = [pos[s] for s in sp]
for s in sp:
    n = s.replace(' subsp. sativus', '').replace(' chinensis', ''); t.text(.08, pos[s], n, style='italic', fontsize=8, va='center')
i = 0
for name, k in BR:                                     # lineage brackets
    q = sp[i:i + k]; i += k; g = D.group[q[0]]
    t.plot([2.13] * 2, [pos[q[0]] - .32, pos[q[-1]] + .32], color=COL[g], lw=1.6, clip_on=False, solid_capstyle='butt')
    t.text(2.20, (pos[q[0]] + pos[q[-1]]) / 2, name, fontsize=8, va='center', color=COL[g])
lin = dict(zip(L.species, L.lineage)); i = 0
for name, k in BR: assert len({lin[s] for s in sp[i:i + k]}) == 1, name; i += k
t.set_xlim(-1.08, 0); t.axis('off')
for s in sp:
    g, r = D.group[s], R.loc[s]
    b.barh(pos[s], r.sampled, color=COL[g], height=.68); b.barh(pos[s], r.usable - r.sampled, left=r.sampled, color=LIGHT[g], height=.68)
    if r.raw > r.usable: b.barh(pos[s], r.raw - r.usable, left=r.usable, fc='white', ec=GREY, hatch='/////', lw=.6, height=.68)
    b.text(r.raw + 14, pos[s], f'{r.raw}', fontsize=7.5, va='center')
    p = 100 * (1 - r.usable / r.raw); c.plot([0, p], [pos[s]] * 2, color='#BBBBBB', lw=1.2, zorder=1); c.plot(p, pos[s], MARK[g], color=COL[g], ms=4.5, clip_on=False, zorder=3)
V = pd.read_csv(DATA / 'variant-exons/figure_table_by_species.csv').set_index(['species', 'type']); TOT = pd.Series(0, index=range(3))
TYPE = [('clean skip (paper candidates)', 'annotated', '#24406E', 'Skipped, same flanks (b)'), ('skipped, flanks differ', 'real_difference', '#7F97C4', 'Skipped, other flanks'),
        ('replaced by exon with other ends', 'real_difference', '#D3DCEE', 'Other exon ends')]
for s in sp:
    x = 0
    for j, (k, col, f, _) in enumerate(TYPE):
        n = int(V.loc[(s, k), col]); TOT[j] += n; assert j or n == R.raw[s]
        d.barh(pos[s], n, left=x, color=f, ec='#24406E', lw=.4, height=.68); x += n
    d.text(x + 50, pos[s], f'{x:,}', fontsize=7.5, va='center')
print(TOT.tolist()); assert TOT.tolist() == [2975, 8925, 4585]
d.set_xlim(0, 3150); d.set_xticks([0, 1000, 2000, 3000], ['0', '1k', '2k', '3k']); d.set_xlabel('Exons skipped\nor changed')
for a in (t, b, c, d): a.set_ylim(max(yy) + .8, -.8)
for a in (b, c, d): a.set_yticks([]); a.spines['left'].set_visible(True); a.grid(axis='x', color=FAINT, lw=.6); a.set_axisbelow(True)
b.set_xlim(0, 610); b.set_xticks(range(0, 601, 200)); b.set_xlabel('Candidate exons\nof 51 nt or less')
c.set_xlim(0, 100); c.set_xticks([0, 25, 50, 75, 100], ['0', '', '50', '', '100']); c.set_xlabel('Not uniquely\nassignable (%)', labelpad=2)
kw = dict(fontsize=8, loc='lower left', handlelength=1.2, handletextpad=.5, borderpad=0, labelspacing=.3)
from matplotlib.legend_handler import HandlerTuple
pair = lambda f: tuple(Patch(color=q) for q in f)
b.legend([pair((PLANT, ANIMAL)), pair((PLANT_LIGHT, ANIMAL_LIGHT)), Patch(fc='white', ec=GREY, hatch='/////', lw=.6)], ['Sampled for RNA-seq', 'Uniquely assignable, not sampled', 'Not uniquely assignable'],
         handler_map={tuple: HandlerTuple(ndivide=None, pad=.15)}, bbox_to_anchor=(-.02, 1.035), **{**kw, 'handlelength': 2})
d.legend(handles=[Patch(fc=f, ec='#24406E', lw=.4, label=l) for _, _, f, l in TYPE], bbox_to_anchor=(-.1, 1.035), **kw)
for x, y, s in ((.005, .995, 'a'), (.45, .995, 'b'), (.668, .899, 'c'), (.768, .995, 'd')): letter(fig, x, y, s)
t.text(-1.0, -1.05, 'Plants', color=PLANT, fontsize=9, va='center'); t.text(-1.0, 12.1, 'Animals', color=ANIMAL, fontsize=9, va='center')
save(fig, 'fig2_species_candidates')

"""Fig. 5. Share of annotation errors by exon length, flanking intron length and years between the two annotations. Descriptive."""
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from style import *
use(); M = DATA / 'main'
S = pd.read_csv(M / 'result_by_species.csv')
P = pd.read_csv(M / 'primary_candidates_all_classes.csv.gz').merge(S[['species', 'kingdom']], on='species')
P = P[P['class'].isin(['error', 'alternative', 'low'])].assign(err=lambda d: d['class'] == 'error', intron=lambda d: d.start - d.up_end - 1 + d.down_start - d.end - 1)
def wilson(k, n, z=1.96):
    p = k / n; d = 1 + z * z / n; c = (p + z * z / 2 / n) / d; h = z * np.sqrt(p * (1 - p) / n + z * z / 4 / n / n) / d; return 100 * (c - h), 100 * (c + h)
fig = plt.figure(figsize=(7.2, 3.3)); W, Y0, HT = .24, .295, .64
ax = [fig.add_axes([x, Y0, W, HT]) for x in (.095, .41, .73)]
def bins(a, v, edges, names):
    out = P.assign(bin=pd.cut(P[v], edges, labels=names)).groupby(['kingdom', 'bin'], observed=False).err.agg(['sum', 'size']); assert out['size'].sum() == len(P)
    for g, o in (('plant', -.13), ('animal', .13)):
        r = out.loc[g]; x = np.arange(len(names)) + o; p = 100 * r['sum'] / r['size']; lo, hi = wilson(r['sum'], r['size'])
        a.vlines(x, lo, hi, color=COL[g], lw=1.4); a.plot(x, p, MARK[g], color=COL[g], ms=5.5)
        for i, (k, n) in enumerate(zip(r['sum'], r['size'])): a.text(i, (-.31 if g == 'plant' else -.39), f'{k}/{n}', transform=a.get_xaxis_transform(), color=COL[g], fontsize=7.5, ha='center', va='center')
    a.set_xticks(range(len(names)), names); a.set_xlim(-.5, len(names) - .5); return out
q = bins(ax[0], 'exon_nt', [0, 15, 30, 51], ['1\u201315', '16\u201330', '31\u201351']); ax[0].set_xlabel('Exon length (nt)')
chk = pd.read_csv(M / 'result_by_length.csv').groupby('kingdom')[['error', 'classified']].agg(list)
for g in ('plant', 'animal'): assert list(q.loc[g]['sum']) == chk.error[g] and list(q.loc[g]['size']) == chk.classified[g]
print(bins(ax[1], 'intron', [0, 1000, 3000, 1e9], ['up to 1', '1\u20133', 'over 3'])); ax[1].set_xlabel('Both flanking introns (kb)')
Y = S.merge(pd.read_csv(M / 'annotation_dates_checked.csv')[['species', 'years_refseq_after_community']], on='species').rename(columns={'years_refseq_after_community': 'gap'})
STEP = {'Prunus persica': -.65, 'Cucumis sativus': .05, 'Hermetia illucens': .65}   # side steps for points on top of each other
for g in ('plant', 'animal'):
    r = Y[Y.kingdom == g].copy(); f = r.classified < 10; r['x'] = r.gap + np.where(r.gap == 0, -2.4 if g == 'plant' else -1.0, 0.)
    for s, d in STEP.items(): r.loc[r.species == s, 'x'] += d
    ax[2].plot(r.x[~f], r.error_pct[~f], MARK[g], color=COL[g], ms=5, mec='white', mew=.5, clip_on=False); ax[2].plot(r.x[f], r.error_pct[f], MARK[g], mfc='white', mec=COL[g], mew=1.1, ms=4.6, clip_on=False)
for s, dx, dy, h in (('Tupaia belangeri chinensis', 0, 7, 'right'), ('Cricetulus griseus', 0, -7, 'center'), ('Xenopus tropicalis', -.5, 0, 'rightx'), ('Glycine max', .5, -1, 'left')):
    r = Y[Y.species == s].iloc[0]; n = s.split(); ax[2].text(r.gap + dx + (.4 if h == 'right' else 0), r.error_pct + dy, f'{n[0][0]}. {n[1]}', style='italic', fontsize=7.5, ha=h.rstrip('x'), va='center')
ax[2].set_xlim(-3.7, 14); ax[2].axvline(.2, color=GREY, lw=.8, ls=(0, (4, 3))); ax[2].set_xticks([-1.7, 1, 5, 9, 13], ['0', '1', '5', '9', '13']); ax[2].set_xlabel('Years from community\nto RefSeq annotation')
for a in ax: a.set_ylim(-3, 103); a.set_yticks([0, 25, 50, 75, 100]); a.tick_params(axis='y', labelsize=7.5); a.grid(axis='y', color=FAINT, lw=.6); a.set_axisbelow(True)
ax[0].set_ylabel('Annotation errors among\nclassified candidates (%)')
for g, t in (('plant', 'Plants'), ('animal', 'Animals')): ax[0].plot([], [], MARK[g], color=COL[g], ms=5.5, label=t)
ax[0].legend(loc='lower right', handletextpad=.2, borderpad=0, bbox_to_anchor=(1.02, .0))
for x, s in ((.005, 'a'), (.355, 'b'), (.675, 'c')): letter(fig, x, .995, s)
fig.legend(handles=[plt.Line2D([], [], marker='s', ls='', mfc='white', mec=PLANT, mew=1.2, ms=5.2, label='Fewer than 10\nclassified candidates')], loc='lower center', bbox_to_anchor=(.855, .012), handletextpad=.3, borderpad=0)
save(fig, 'fig5_exon_intron_length')

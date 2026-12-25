"""Fig. 7. Eight candidate exons of shared transcription factor families, run by run. LAB below shortens the tissue names of the sample records.
Grey rows: fewer than 10 informative reads, 2·min(L, R) + S, so no PSI. Shaded: PSI of 0.9 or more. Above the dashed line: brain, eye, head or antenna samples."""
import pandas as pd
import matplotlib.pyplot as plt
from style import *
use(); M = DATA / 'main'
J = pd.read_csv(M / 'fig7_junction_counts.csv'); K = pd.read_csv(M / 'fig7_exons.csv').set_index(['species', 'id'])
R = pd.read_csv(DATA / 'main/fig7_runs.csv').set_index('run_accession')
LAB = {'SRR11243945': 'Taproot', 'SRR15096351': 'Root', 'SRR2148980': 'Bracts', 'SRR10201888': 'Petiole', 'SRR2148979': 'Buds', 'SRR12848058': 'Xylem', 'SRR2148999': 'Seeds', 'SRR12329089': 'Bud',
       'SRR1619445': 'Cerebellum', 'SRR488565': 'Brain', 'SRR6820422': 'Retina', 'SRR504696': 'Liver', 'SRR507781': 'Liver', 'SRR9031295': 'Spleen lymphocytes', 'SRR9176619': 'Spleen lymphocytes',
       'DRR775104': 'Brain', 'SRR17617340': 'Eye', 'ERR1331707': 'Liver', 'SRR29516995': 'Spleen', 'DRR502190': 'Adult head', 'SRR10233312': 'Antennae', 'DRR426824': 'Fat body', 'SRR29823054': 'Fat body',
       'DRR502200': 'Malpighian tubules', 'DRR502201': 'Malpighian tubules', 'DRR468819': 'Midgut', 'ERR4326440': 'Midgut', 'DRR667134': 'Whole larva', 'SRR10158821': 'Whole larva'}
NEURAL = ['SRR488565', 'SRR1619445', 'SRR6820422', 'DRR775104', 'SRR17617340', 'DRR502190', 'SRR10233312']
CASE = [('Daucus carota subsp. sativus', 'cs230', 'E2FC'), ('Daucus carota subsp. sativus', 'cs249', 'MADS-box'), ('Zingiber officinale', 'cs1824', 'MADS-box'), ('Lactuca serriola', 'cs36', 'MADS-box'),
        ('Struthio camelus', 'cs263', 'CAMTA1'), ('Tupaia belangeri chinensis', 'cs2876', 'CAMTA1'), ('Hermetia illucens', 'cs62', 'CAMTA1'), ('Tupaia belangeri chinensis', 'cs3179', 'TFDP2')]
fig = plt.figure(figsize=(7.2, 8.0)); top, ph, gap = 0.9554, 0.1867, 0.0529
for i, (s, e, fam) in enumerate(CASE):
    col, row = (0, i) if i < 4 else (1, i - 4); g = 'plant' if i < 4 else 'animal'; k = K.loc[(s, e)]
    q = J[(J.species == s) & (J.id == e)].copy(); assert len(q) == 10
    q['name'] = [LAB.get(r, R.organ[r].capitalize()) for r in q.run]; q['neural'] = q.run.isin(NEURAL)
    q['m'] = 2 * q[['L', 'R']].min(axis=1); q['tot'] = q.m + q.S; q['psi'] = (q.m / q.tot).where(q.tot >= 10); assert q.psi.notna().sum() == k.samples
    q['o'] = [NEURAL.index(r) if r in NEURAL else 99 for r in q.run]; q = q.sort_values(['o', 'name', 'run']).reset_index(drop=True)
    x0 = .150 + .505 * col; a = fig.add_axes([x0, top - ph - row * (ph + gap), .165, ph])
    a.axvspan(.9, 1.04, color='#E9E9E6', lw=0)
    if q.neural.any(): a.axhline(q.neural.sum() - .5, color=GREY, lw=.7, ls=(0, (4, 3)), xmin=-.80, xmax=1.95, clip_on=False)
    for y, r in q.iterrows():
        ok = pd.notna(r.psi); c = 'black' if ok else '#6B6B6B'
        if ok: a.plot([0, r.psi], [y, y], color=LIGHT[g], lw=1.4, zorder=2); a.plot(r.psi, y, MARK[g], color=COL[g], ms=4.6, zorder=3, clip_on=False)
        a.text(-.09, y, r['name'], fontsize=7.5, ha='right', va='center', color=c)
        for n, x in (('L', 1.30), ('R', 1.60), ('S', 1.88)): a.text(x, y, f'{r[n]}', fontsize=7.5, ha='right', va='center', color=c)
    for n, x in (('L', 1.30), ('R', 1.60), ('S', 1.88)): a.text(x, -1.05, n, fontsize=7.5, style='italic', ha='right', va='center')
    w = s.split(); a.text(-.80, -1.05, f'$\\it{{{w[0][0]}.}}$ $\\it{{{w[1]}}}$ {fam}, {k.exon_nt} nt', fontsize=8, va='center', color=COL[g])
    a.set_xlim(-.04, 1.04); a.set_ylim(9.6, -.6); a.set_yticks([]); a.set_xticks([0, .5, .9], ['0', '0.5', '0.9'])
    a.set_xlabel('PSI', labelpad=1) if i in (3, 7) else a.tick_params(labelbottom=False)
    letter(fig, x0 - .145, top - row * (ph + gap) + 0.0332, 'abcdefgh'[i])
save(fig, 'fig7_cases')

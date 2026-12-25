"""Fig. S1. The difference between plants and animals in all planned and post hoc analyses (a) and with one species or lineage left out (b)."""
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from style import *
use(); B = DATA / 'main/sensitivity_r453'
M = pd.read_csv(B / 'sensitivity_models.csv').set_index('analysis'); O = pd.read_csv(DATA / 'organ-matched/result24/result24.model.csv', index_col=0); L = pd.read_csv(B / 'leave_one_out.csv')
G = [(None, [('primary', 'Primary analysis')]),
     ('Equal numbers of organs', [('design4', 'Four organs, one run each'), ('design3_no_whole_body', 'Three organs, no whole-body samples'), ('exon3', 'Three informative organs per exon')]),
     ('Other sets, limits and lineages', [('lt10_candidates_out', 'Without species with fewer than 10 sampled candidates'), ('high_loss_4_out', 'Without 4 plants with >50% not uniquely assignable'), ('soybean_grape_out', 'Without $\\it{G. max}$ and $\\it{V. vinifera}$'),
      ('informative_ge3', 'At least 3 informative runs'), ('le3nt_out', 'Without exons of 3 nt or less'), ('psi80', 'PSI limit 0.8'), ('psi95', 'PSI limit 0.95'), ('reads5', 'Read limit 5'), ('reads20', 'Read limit 20'),
      ('lineages10', '$\\it{P. somniferum}$, $\\it{A. trichopoda}$ as one lineage')]),
     ('Primary model plus one covariate', [('cov_organs', 'Number of organs'), ('cov_community_year', 'Year of the community annotation'), ('cov_year_gap', 'Years between the annotations'), ('cov_intron', 'Flanking intron length'),
      ('cov_exon_length', 'Exon length'), ('cov_informative_samples', 'Number of informative runs')]),
     ('Post hoc, after the results were known', [('ph14', 'Without 14 exons skipped by a RefSeq transcript'), ('phall', 'Without exons inside any RefSeq intron')])]
V = pd.read_csv(DATA / 'validation/effect_of_refseq_skip_definition.csv').set_index('analysis')                 # separate code, own bootstrap
for k, n in (('ph14', 'without 14 exons whose flanks a RefSeq transcript joins'), ('phall', 'without all exons spanned by any RefSeq intron of the gene')): M.loc[k, ['diff_pp', 'diff_lo', 'diff_hi']] = V.loc[n, ['diff_pp', 'diff_lo', 'diff_hi']].astype(float).values
assert {k for _, r in G for k, _ in r} == set(M.index) | {'design4', 'design3_no_whole_body', 'exon3'}
P0 = M.diff_pp['primary']; fig = plt.figure(figsize=(7.2, 7.2)); Y0, HT = .085, .885
a = fig.add_axes([.408, Y0, .130, HT]); b = fig.add_axes([.86, Y0, .125, HT]); y = 0
for t, rows in G:
    if t: y += .55; a.text(-290, y, t, fontsize=8, va='center', color=GREY); y += 1
    for k, name in rows:
        d, lo, hi = (O.loc['gap_pp', k], O.loc['gap_lo', k], O.loc['gap_hi', k]) if k in O.columns else M.loc[k, ['diff_pp', 'diff_lo', 'diff_hi']]
        delta = k in O.columns; a.plot([lo, hi], [y, y], color=DARK, lw=1.2, ls=(0, (2.2, 1.2)) if delta else '-', solid_capstyle='butt'); a.plot(d, y, 'D', ms=4.6, mfc='white' if delta else DARK, mec=DARK, mew=1)
        a.text(-290 if not t else -284.5, y, name, fontsize=7.5, va='center'); a.text(71, y, f'{d:.1f} ({lo:.1f} to {hi:.1f})'.replace('-', '\u2212'), fontsize=7.5, va='center'); y += 1
a.set_ylim(y - .4, -.7); a.set_xlim(-28, 65); a.set_xticks([-25, 0, 25, 50], ['\u221225', '0', '25', '50'])
z = 0
for kind, head in (('species', 'One species left out'), ('lineage', 'One lineage left out')):
    q = L[L.analysis.str.startswith(kind + ':')].assign(name=lambda d: d.analysis.str.split(': ').str[1]).sort_values('diff_pp', ascending=False)
    assert len(q) == {'species': 24, 'lineage': 11}[kind]
    b.text(-3, z, head, fontsize=8, va='center', ha='right', color=GREY); z += 1
    for r in q.itertuples():
        w = r.name.split(); nm = f'{w[0][0]}. {w[1]}' if kind == 'species' else {'ray-finned fish': 'Ray-finned fishes'}.get(r.name, r.name[0].upper() + r.name[1:] + ('' if r.name[0].isupper() else 's'))
        k = pd.read_csv(DATA / 'main/stats-plan/lineages.csv').set_index('species' if kind == 'species' else 'lineage').kingdom[r.name]; k = k if isinstance(k, str) else k.iloc[0]
        b.plot(r.diff_pp, z, MARK[k], ms=4.6, color=COL[k]); b.text(-3, z, nm, fontsize=7.5, va='center', ha='right', style='italic' if kind == 'species' else 'normal'); z += 1
    z += .5
b.set_ylim(z - .9, -.7); b.set_xlim(0, 40); b.set_xticks([0, 10, 20, 30, 40])
for q in (a, b): q.set_yticks([]); q.spines['left'].set_visible(False); q.axvline(P0, color='#999999', lw=.8, ls=(0, (1, 1.6)), zorder=0); q.axvline(0, color=DARK, lw=.8, ls=(0, (4, 3)), zorder=0)
fig.text(.55, .012, 'Difference, plants minus animals (percentage points)', fontsize=9, ha='center', va='bottom')
h = [Line2D([], [], marker='s', ls='', color=PLANT, ms=4.6, label='Plant'), Line2D([], [], marker='o', ls='', color=ANIMAL, ms=4.6, label='Animal')]
fig.legend(handles=h, loc='upper right', bbox_to_anchor=(.995, 1.004), ncol=2, handletextpad=.1, columnspacing=.8, borderpad=0)
for x, s in ((.005, 'a'), (.705, 'b')): letter(fig, x, .998, s)
save(fig, 'figS1_sensitivity')

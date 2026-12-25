"""Fig. S5. RNA check of short exons that the community models skip or change in another way than the candidates (post hoc).
a, the three types; b, what the annotations alone say; c, d, RNA result by type; e, by species."""
import numpy as np, pandas as pd
import matplotlib.pyplot as plt
from matplotlib.patches import Patch, Rectangle
from style import *
use(); W = DATA / 'variant-exons'
A = pd.read_csv(W / 'figure_table_totals.csv').set_index(['kingdom', 'type']); B = pd.read_csv(W / 'figure_table_by_species.csv'); S = pd.read_csv(W / 'summary_and_sensitivity.csv').set_index('set')
TY = [('clean skip (paper candidates)', None, 'Skipped, same flanks', '(candidates)'), ('skipped, flanks differ', 'skipped', 'Skipped, other flanks', ''), ('replaced by exon with other ends', 'boundary', 'Other exon ends', '')]
SHORT, FLANK, NAVY = '#E0A526', '#8A8F98', '#24406E'
fig = plt.figure(figsize=(7.2, 7.5)); T = dict(fontsize=8, va='center')

# a: the three types
a = fig.add_axes([.02, .725, .50, .245]); a.set_xlim(0, 10); a.set_ylim(9.0, 0); a.axis('off')
def ex(x, w, y, c): a.add_patch(Rectangle((x, y - .36), w, .72, fc=c, ec=DARK, lw=.7, zorder=3))
def ln(x0, x1, y): a.plot([x0, x1], [y, y], color=DARK, lw=1, zorder=1)
for i, (_, _, t, u) in enumerate(TY):
    y = 1.0 + 3.0 * i; a.text(0, y - .55, f'{t} {u}'.strip(), color=NAVY, **T)
    for z, n in ((y + .45, 'RefSeq'), (y + 1.4, 'Community')): a.text(.35, z, n, fontsize=7.5, va='center'); ln(3.6, 8.6, z); ex(2.4, 1.6, z, FLANK)
    ex(5.9, .55, y + .45, SHORT); ex(8.3, 1.5, y + .45, FLANK)
    if i == 0: ex(8.3, 1.5, y + 1.4, FLANK)
    if i == 1: ex(7.75, 2.05, y + 1.4, FLANK)
    if i == 2: ex(8.3, 1.5, y + 1.4, FLANK); ex(5.9, 1.05, y + 1.4, SHORT)

# b: annotation only
b = fig.add_axes([.19, .565, .245, .115]); CAT = [('real_difference', NAVY, 'Different structure'), ('refseq_gap_correction', '#7F97C4', 'RefSeq corrects the genome sequence'), ('refseq_has_both_forms', '#D3DCEE', 'RefSeq has both forms'), ('other_reasons', 'white', 'Other')]
y = 0; tot = np.zeros(4, int)
for t in TY[1:]:
    for g in ('plant', 'animal'):
        r, x = A.loc[(g, t[0])], 0; assert sum(r[k] for k, _, _ in CAT) == r.annotated; tot += [int(r[k]) for k, _, _ in CAT]
        for k, c, _ in CAT: b.barh(y, r[k], left=x, color=c, ec=NAVY, lw=.5, height=.72); x += r[k]
        b.text(x + 150, y, f'{int(r.real_difference):,} of {int(r.annotated):,}', fontsize=7.5, va='center'); b.text(-190, y, g.capitalize() + 's', fontsize=7.5, va='center', ha='right', color=COL[g]); y += 1
    b.text(-2650, y - 1.5, t[2].replace(', ', ',\n').replace('exon ends', 'exon\nends'), fontsize=8, va='center', ha='right', linespacing=1.05, color=NAVY); y += .5
print('annotation', tot)
b.set(xlim=(0, 9000), ylim=(4.1, -.6), yticks=[], xticks=[0, 3000, 6000, 9000]); b.set_xticklabels(['0', '3k', '6k', '9k']); b.set_xlabel('Exons, annotations only', labelpad=2)
fig.legend(handles=[Patch(fc=c, ec=NAVY, lw=.5, label=t) for _, c, t in CAT], loc='upper left', bbox_to_anchor=(.02, .515), ncol=2, handlelength=1.1, handletextpad=.4, columnspacing=1, borderpad=0, labelspacing=.3)

# c, d: RNA
c = fig.add_axes([.20, .125, .135, .29]); d = fig.add_axes([.365, .125, .12, .29])
CLS = [('refseq_form_only', DARK, None, 'RefSeq form only'), ('both_forms', '#E0A526', None, 'Both forms'), ('other_form_only', '#F3DDA6', None, 'Other form only'), ('undetermined', 'white', '/////', 'Not classified')]
def wilson(k, n, z=1.959964): p = k / n; m = (p + z * z / 2 / n) / (1 + z * z / n); h = z * np.sqrt(p * (1 - p) / n + z * z / 4 / n / n) / (1 + z * z / n); return 100 * (m - h), 100 * (m + h)
def boot(q):                                   # species resampled
    s = q[q.classified > 0][['refseq_form_only', 'classified']].values.astype(float); i = np.random.default_rng(20261224).integers(0, len(s), (2000, len(s))); return np.percentile(100 * s[i, 0].sum(1) / s[i, 1].sum(1), [2.5, 97.5])
y = 0
for t in TY:
    y0 = y
    for g in ('plant', 'animal'):
        r, x = A.loc[(g, t[0])], 0; q = B[(B.type == t[0]) & (B.kingdom == g)]; assert q.classified.sum() == r.classified
        for k, f, h, _ in CLS: w = 100 * r[k] / r.rna_tested; c.barh(y, w, left=x, fc=f, ec=GREY, hatch=h, lw=.5, height=.68); x += w
        assert abs(x - 100) < 1e-9
        c.text(-6, y, g.capitalize() + 's', fontsize=7.5, va='center', ha='right', color=COL[g])
        pts = [(r.refseq_form_only, r.classified, boot(q), True)]
        if t[1]:
            k = S.loc[f'PRIMARY {t[1]}|{g}']; print(t[1], g, pts[0][2].round(1), k.boot_lo, k.boot_hi); assert k.classified == r.classified; pts = [(k.refseq_always, k.classified, (k.boot_lo, k.boot_hi), True)]
        if t[1] == 'boundary': k = S.loc[f'boundary|{g}|without read-through']; pts.append((k.refseq_always, k.classified, (k.boot_lo, k.boot_hi), False))
        for (n, N, bo, full) in pts:
            yy = y + (0 if len(pts) == 1 else -.19 if full else .25); lo, hi = wilson(n, N); p = 100 * n / N
            d.plot(bo, [yy, yy], color=COL[g], lw=.9, zorder=2); d.plot([lo, hi], [yy, yy], color=pale(COL[g], .4), lw=3, solid_capstyle='butt', zorder=2)
            d.plot(p, yy, MARK[g], ms=5, mfc=COL[g] if full else 'white', mec=COL[g], mew=1.1, zorder=3); d.text(107, yy, f'{n:.0f}/{N:.0f}', fontsize=7, va='center'); print(t[2], g, n, N, round(p, 1), np.round(bo, 1))
        y += 1
    c.text(-62, y0 + .5, {0: 'Skipped,\nsame\nflanks', 1: 'Skipped,\nother\nflanks', 2: 'Other\nexon\nends'}[TY.index(t)], fontsize=8, va='center', ha='right', linespacing=1.05, color=NAVY); y += .55
for q in (c, d): q.set(ylim=(6.75, -.6), xlim=(0, 100), yticks=[], xticks=[0, 50, 100])
c.set_xlabel('Sampled\nexons (%)'); d.set_xlabel('RefSeq form only,\nof classified (%)'); d.grid(axis='x', color=FAINT, lw=.6); d.set_axisbelow(True)
fig.legend(handles=[Patch(fc=f, ec=GREY, hatch=h, lw=.5, label=t) for _, f, h, t in CLS], loc='lower left', bbox_to_anchor=(.02, .008), ncol=2, handlelength=1.1, handletextpad=.4, columnspacing=1, borderpad=0, labelspacing=.3)
fig.legend(handles=[plt.Line2D([], [], marker='o', ls='', mfc='white', mec=GREY, mew=1.1, ms=5, label='Without reads that\nrun past the exon end')], loc='lower left', bbox_to_anchor=(.345, .008), handletextpad=.1, borderpad=0, handlelength=1.4)

# e: species, order of Fig. 2
SP = ['Glycine max', 'Prunus persica', 'Cucumis sativus', 'Juglans regia', 'Raphanus sativus', 'Vitis vinifera', 'Daucus carota subsp. sativus', 'Lactuca serriola', 'Papaver somniferum', 'Sorghum bicolor', 'Zingiber officinale', 'Amborella trichopoda',
      'Cricetulus griseus', 'Tupaia belangeri chinensis', 'Struthio camelus', 'Caretta caretta', 'Xenopus tropicalis', 'Perca fluviatilis', 'Silurus meridionalis', 'Hermetia illucens', 'Photinus pyralis', 'Homarus americanus', 'Mizuhopecten yessoensis', 'Pomacea canaliculata']
assert sorted(SP) == sorted(set(B.species)); K = B.set_index(['species', 'type'])
E = [fig.add_axes([x, .125, .095, .80]) for x in (.668, .843)]
for q, t in zip(E, TY[1:]):
    for i, s in enumerate(SP):
        r = K.loc[(s, t[0])]; g = r.kingdom; y = i + (1.2 if g == 'animal' else 0); few = r.classified < 10; p = 100 * r.refseq_form_only / r.classified
        q.plot([0, p], [y, y], color=LIGHT[g], lw=1.3, zorder=2); q.plot(p, y, MARK[g], ms=4.6, mfc='white' if few else COL[g], mec=COL[g], mew=1.1, zorder=3, clip_on=False)
        q.text(108, y, f'{r.refseq_form_only:.0f}/{r.classified:.0f}', fontsize=7, va='center')
        if q is E[0]: w = s.split(); q.text(-11, y, f'{w[0][0]}. {w[1]}', style='italic', fontsize=7.5, va='center', ha='right', color=COL[g])
    q.set(xlim=(0, 100), ylim=(25, -.7), yticks=[], xticks=[0, 50, 100]); q.grid(axis='x', color=FAINT, lw=.6); q.set_axisbelow(True)
    q.text(0, -1.35, t[2].replace(', ', ',\n').replace('exon ends', 'exon\nends'), fontsize=8, va='center', linespacing=1.05, color=NAVY)
fig.text(.803, .062, 'RefSeq form only, of classified (%)', fontsize=9, ha='center', va='bottom')
fig.legend(handles=[plt.Line2D([], [], marker='s', ls='', mfc='white', mec=PLANT, mew=1.1, ms=4.6, label='Fewer than 10 classified exons')], loc='lower left', bbox_to_anchor=(.66, .018), handletextpad=.1, borderpad=0)
for x, y, s in ((.005, .998, 'a'), (.005, .70, 'b'), (.005, .445, 'c'), (.345, .445, 'd'), (.56, .998, 'e')): letter(fig, x, y, s)
c.text(-6, -1.05, 'RNA-seq (post hoc)', fontsize=8, va='center')
save(fig, 'figS5_other_shapes_rna')

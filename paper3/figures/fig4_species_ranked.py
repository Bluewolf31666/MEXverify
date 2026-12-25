"""Fig. 4. a, share of annotation errors among classified candidates, species ranked. b, model difference between plants and animals."""
import re
import pandas as pd
import matplotlib.pyplot as plt
from style import *
use()
D = pd.read_csv(DATA / 'main/result_by_species.csv')
fig = plt.figure(figsize=(7.2, 4.9)); a = fig.add_axes([.165, .13, .255, .815]); b = fig.add_axes([.70, .13, .155, .815])
q = D.sort_values(['error_pct', 'classified'], ascending=False).reset_index(drop=True)          # one row per species
for y, r in q.iterrows():
    few = r.classified < 10; w = r.species.split(); g = r.kingdom
    a.plot([0, r.error_pct], [y, y], color=LIGHT[g], lw=1.4, zorder=2)
    a.plot(r.error_pct, y, MARK[g], ms=4.8 if few else 5.6, mfc='white' if few else COL[g], mec=COL[g], mew=1.2 if few else .5, zorder=3, clip_on=False)
    a.text(-5, y, f'{w[0][0]}. {w[1]}', style='italic', fontsize=7.5, va='center', ha='right', color=COL[g]); a.text(107, y, f'{r.error}/{r.classified}', fontsize=7.5, va='center')
a.set_ylim(23.7, -.7); a.set_xlim(0, 100); a.set_xticks([0, 25, 50, 75, 100]); a.set_yticks([]); a.grid(axis='x', color=FAINT, lw=.6); a.set_axisbelow(True)
a.set_xlabel('Annotation errors among\nclassified candidates (%)')
for g, t in (('plant', 'Plant'), ('animal', 'Animal')): a.plot([], [], MARK[g], color=COL[g], ms=5.6, label=t)
a.legend(loc='lower center', bbox_to_anchor=(.5, 1.0), ncol=2, handletextpad=.1, columnspacing=1, borderpad=0)
# b
ROW = [('primary', 'Primary analysis'), ('no_le3nt', 'Without exons of 3 nt or less'), ('ge3samples', 'At least 3 informative runs'),
       ('no_lt10', 'Without 3 species with fewer\nthan 10 sampled candidates'), ('no_overlap12', 'Without the 2 species of our\nearlier papers'), ('no_highloss', 'Without 4 plants with >50%\nnot uniquely assignable')]
for y, (f, t) in enumerate(ROW):
    s = (DATA / f'main/model_output/{f}.txt').read_text()
    d, lo, hi = map(float, re.search(r'percentage points: (\S+)\s+95% bootstrap interval: (\S+) (\S+)', s).groups()); print(f, d, lo, hi)
    y += .5 * (y > 0); m = y == 0; c = DARK if m else GREY
    b.plot([lo, hi], [y, y], color=c, lw=2 if m else 1.2, solid_capstyle='butt'); b.plot(d, y, 'D', color=c, ms=6 if m else 4.5)
    b.text(68, y, f'{d:.1f} ({lo:.1f} to {hi:.1f})'.replace('-', '\u2212'), fontsize=7.5, va='center')
    b.text(-37, y, t, fontsize=8, va='center', ha='right', linespacing=1.1)
b.axvline(0, color=DARK, lw=.8, ls=(0, (4, 3)), zorder=0); b.set_xlim(-32, 66); b.set_ylim(6.1, -.6); b.set_yticks([]); b.spines['left'].set_visible(False)
b.set_xticks([-25, 0, 25, 50], ['\u221225', '0', '25', '50']); b.set_xlabel('Difference, plants minus\nanimals (percentage points)')
for x, s in ((.005, 'a'), (.485, 'b')): letter(fig, x, .998, s)
fig.legend(handles=[plt.Line2D([], [], marker='s', ls='', mfc='white', mec=PLANT, mew=1.2, ms=5.2, label='Fewer than 10\nclassified\ncandidates')], loc='lower left', bbox_to_anchor=(.005, .005), handletextpad=.2, borderpad=0)
save(fig, 'fig4_species_ranked')

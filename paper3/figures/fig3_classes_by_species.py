"""Fig. 3. RNA classification of the candidates in each of the 24 species."""
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
from style import *
use()
D = pd.read_csv(DATA / 'main/result_by_species.csv').set_index('species')
L = pd.read_csv(DATA / 'main/stats-plan/lineages.csv').set_index('species').lineage
assert (D.exons == D.classified + D.undetermined + D.no_rna).all() and (D.classified == D.error + D.alternative + D.low).all()
LAB = {'rosid': 'Rosids', 'asterid': 'Asterids', 'Ranunculales': 'Ranunculales', 'monocot': 'Monocots', 'Amborellales': 'Amborellales', 'mammal': 'Mammals',
       'sauropsid': 'Sauropsids', 'amphibian': 'Amphibians', 'ray-finned fish': 'Ray-finned fishes', 'arthropod': 'Arthropods', 'mollusc': 'Molluscs'}
SP = ['Glycine max', 'Prunus persica', 'Cucumis sativus', 'Juglans regia', 'Raphanus sativus', 'Vitis vinifera', 'Daucus carota subsp. sativus', 'Lactuca serriola',
      'Papaver somniferum', 'Sorghum bicolor', 'Zingiber officinale', 'Amborella trichopoda', 'Cricetulus griseus', 'Tupaia belangeri chinensis', 'Struthio camelus',
      'Caretta caretta', 'Xenopus tropicalis', 'Perca fluviatilis', 'Silurus meridionalis', 'Hermetia illucens', 'Photinus pyralis', 'Homarus americanus',
      'Mizuhopecten yessoensis', 'Pomacea canaliculata']                       # the order of Fig. 2
assert sorted(SP) == sorted(D.index)
pos = {s: i + (1.3 if D.kingdom[s] == 'animal' else 0) for i, s in enumerate(SP)}; top = max(pos.values())
fig = plt.figure(figsize=(7.2, 6.1)); Y0, HT = .125, .81
a = fig.add_axes([.395, Y0, .255, HT]); b = fig.add_axes([.745, Y0, .195, HT])
CLS = [('error', DARK, None, 'Annotation error'), ('alternative', '#E0A526', None, 'Putative alternative splicing'), ('low', '#F3DDA6', None, 'Low inclusion'),
       ('undetermined', 'white', '/////', 'Too few reads'), ('no_rna', 'white', None, 'No junction reads')]
for s in SP:
    r, y = D.loc[s], pos[s]; g = r.kingdom; few = r.classified < 10
    a.plot([r.lo, r.hi], [y, y], color=COL[g], lw=1.3, solid_capstyle='butt', zorder=2)
    a.plot(r.error_pct, y, MARK[g], ms=5.5, mfc='white' if few else COL[g], mec=COL[g], mew=1.2, zorder=3, clip_on=False)
    a.text(106, y, f'{r.error}/{r.classified}', fontsize=7.5, va='center')
    x = 0
    for k, c, h, _ in CLS:
        w = 100 * r[k] / r.exons; b.barh(y, w, left=x, height=.7, fc=c, ec=GREY, hatch=h, lw=.5); x += w
    b.text(104, y, f'{r.exons}', fontsize=7.5, va='center')
    a.text(-92, y, s.replace(' subsp. sativus', '').replace(' chinensis', ''), style='italic', fontsize=8, va='center')
i = 0
while i < 24:                                                                  # lineage brackets
    j = i
    while j + 1 < 24 and L[SP[j + 1]] == L[SP[i]]: j += 1
    y0, y1, g = pos[SP[i]], pos[SP[j]], D.kingdom[SP[i]]
    a.plot([-97] * 2, [y0 - .32, y1 + .32], color=COL[g], lw=1.6, clip_on=False, solid_capstyle='butt')
    a.text(-100, (y0 + y1) / 2, LAB[L[SP[i]]], fontsize=8, va='center', ha='right', color=COL[g]); i = j + 1
for q in (a, b): q.set_ylim(top + .8, -.8); q.set_yticks([]); q.spines['left'].set_visible(True); q.set_xlim(0, 100); q.set_xticks([0, 25, 50, 75, 100])
a.grid(axis='x', color=FAINT, lw=.6); a.set_axisbelow(True)
a.set_xlabel('Annotation errors among\nclassified candidates (%)'); b.set_xlabel('Sampled\ncandidates (%)')
for q, x, s in ((a, 106, '$n$/$N$'), (b, 104, '$N$')): q.text(x, -1.15, s, fontsize=8, va='center')
a.text(-92, -1.15, 'Plants', color=PLANT, fontsize=9, va='center'); a.text(-92, 12.15, 'Animals', color=ANIMAL, fontsize=9, va='center')
h = [Patch(fc=c, ec=GREY, hatch=k, lw=.5, label=t) for _, c, k, t in CLS]
fig.legend(handles=h, loc='lower right', bbox_to_anchor=(.99, -.005), ncol=5, handlelength=1.2, handletextpad=.4, columnspacing=1.2)
for x, s in ((.012, 'a'), (.715, 'b')): letter(fig, x, .995, s)
fig.legend(handles=[plt.Line2D([], [], marker='s', ls='', mfc='white', mec=PLANT, mew=1.2, ms=5.2, label='Fewer than 10\nclassified candidates')], loc='lower left', bbox_to_anchor=(.02, .045), handletextpad=.3, borderpad=0)
save(fig, 'fig3_classes_by_species')

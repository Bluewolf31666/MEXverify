"""Shared look, input folder and saving of all figures. Final width 174 mm, smallest text 8 pt."""
import os
from pathlib import Path
import matplotlib as mpl
mpl.use('Agg')                                 # files only, no window
import matplotlib.pyplot as plt

DATA = Path(__file__).resolve().parent / 'data'
OUT = Path(os.environ.get('FIGURE_OUT', Path(__file__).resolve().parent / 'output'))

WIDTH_MM, MIN_PT = 174, 8                      # final size, set in save()

ANIMAL, PLANT = '#B5532A', '#1F6F78'          # the kingdom colours, in every figure
ANIMAL_LIGHT, PLANT_LIGHT = '#E3B49E', '#9CC5CA'
GREY, DARK, FAINT = '#6B6B6B', '#333333', '#E8E8E8'
MARK = {'animal': 'o', 'plant': 's'}           # and the kingdom markers
COL = {'animal': ANIMAL, 'plant': PLANT}
LIGHT = {'animal': ANIMAL_LIGHT, 'plant': PLANT_LIGHT}

# the eight species of the tissue part: label, marker, colour (the diamond is kept for "without brain")
TISSUE = {k: (f'$\\it{{{n}}}$', m, c) for k, n, m, c in (
    ('human', 'H. sapiens', 'o', ANIMAL), ('chicken', 'G. gallus', '^', ANIMAL), ('zebrafish', 'D. rerio', 'v', ANIMAL), ('fly', 'D. melanogaster', 'P', ANIMAL),
    ('arabidopsis', 'A. thaliana', 's', PLANT), ('medicago', 'M. truncatula', '*', PLANT), ('brachypodium', 'B. distachyon', 'X', PLANT), ('rice', 'O. sativa', 'p', PLANT))}
MSIZE = {'*': 6.5}


def use():
    mpl.rcParams.update({
        'font.family': 'sans-serif', 'font.sans-serif': ['Arial', 'Liberation Sans', 'Helvetica', 'DejaVu Sans'],
        'mathtext.fontset': 'custom', 'mathtext.rm': 'sans', 'mathtext.it': 'sans:italic', 'mathtext.bf': 'sans:bold',
        'font.size': 9, 'axes.labelsize': 9, 'axes.titlesize': 9, 'legend.fontsize': 8, 'xtick.labelsize': 7.5, 'ytick.labelsize': 9,
        'axes.spines.top': False, 'axes.spines.right': False, 'axes.linewidth': .8, 'xtick.major.width': .8, 'ytick.major.width': .8,
        'legend.frameon': False, 'savefig.dpi': 400, 'pdf.fonttype': 42, 'ps.fonttype': 42, 'hatch.linewidth': .5})


def letter(fig, x, y, s):
    fig.text(x, y, s, fontsize=11, fontweight='bold', ha='left', va='top')


def pale(colour, share):                       # solid colour in place of transparency, which EPS lacks
    return tuple(1 - share * (1 - v) for v in mpl.colors.to_rgb(colour))


def save(fig, name):
    """Bring the figure to the journal's page width, with no text below MIN_PT, and write PNG and PDF."""
    fig.set_size_inches(WIDTH_MM / 25.4, fig.get_size_inches()[1]); fig.canvas.draw()
    for t in fig.findobj(mpl.text.Text): t.set_fontsize(max(t.get_fontsize(), MIN_PT))
    OUT.mkdir(parents=True, exist_ok=True)
    for e in ('png', 'pdf'): fig.savefig(OUT / f'{name}.{e}')

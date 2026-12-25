"""Draw every figure: python make_all.py            (PNG and PDF go to output/)
Only some:               python make_all.py fig2 figS5
Another output folder:   python make_all.py --out DIR
Every fig*.py in this folder is run, so a new figure needs only its script and its tables in data/."""
import argparse, os, subprocess, sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
p = argparse.ArgumentParser(description='Draw the figures.')
p.add_argument('figures', nargs='*', help='figure numbers such as fig2 or figS5 (default: all)')
p.add_argument('--out', default=HERE / 'output', type=Path, help='output folder (default: output/)')
a = p.parse_args()
scripts = {f.stem.split('_')[0]: f for f in sorted(HERE.glob('fig*_*.py'))}
unknown = set(a.figures) - set(scripts)
if unknown: p.error(f"no such figure: {', '.join(sorted(unknown))}; there are {', '.join(scripts)}")
env = {**os.environ, 'PYTHONPATH': str(HERE), 'FIGURE_OUT': str(a.out.resolve())}; failed = []
for k in a.figures or scripts:
    r = subprocess.run([sys.executable, str(scripts[k])], env=env, capture_output=True, text=True)
    print(k, 'failed' if r.returncode else 'ok', flush=True)
    if r.returncode: failed.append(k); print(r.stderr, file=sys.stderr)
print(f'{len(a.figures or scripts) - len(failed)} drawn in {a.out.resolve()}')
sys.exit(bool(failed))

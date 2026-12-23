"""Shared settings and data access for the manuscript figures.
Data directory: environment variable VOSB_DATA (default: <repo>/data). Expected files (see data/README.md):
  c1_results_main.jsonl   campaign-1 results (held-out comparison, 1 file)
Everything else is computed here or by the scripts in core/ and analysis/."""
import os, sys, json
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(HERE)
DATA = os.environ.get('VOSB_DATA', os.path.join(REPO, 'data'))
OUT = os.environ.get('VOSB_FIGOUT', os.path.join(HERE, 'svg'))
os.makedirs(OUT, exist_ok=True)
sys.path.insert(0, os.path.join(REPO, 'core'))
sys.path.insert(0, os.path.join(REPO, 'analysis'))

BL, OR, GR, RD, TL = '#2a6fbb', '#d9731a', '#6b6b6b', '#b23b3b', '#2a9d8f'
plt.rcParams.update({'font.size': 10, 'axes.spines.top': False, 'axes.spines.right': False, 'axes.grid': True,
                     'grid.alpha': .25, 'figure.dpi': 150, 'svg.fonttype': 'path'})   # 'path': text as outlines, no font dependence


def save(fig, name):
    """Write SVG (and a PNG preview if VOSB_PNG=1)."""
    p = os.path.join(OUT, name + '.svg'); fig.savefig(p, format='svg')
    if os.environ.get('VOSB_PNG') == '1': fig.savefig(os.path.join(OUT, name + '.png'), dpi=200)
    plt.close(fig); print('wrote', p)


def c1_rows():
    f = os.path.join(DATA, 'c1_results_main.jsonl')
    if not os.path.exists(f): raise SystemExit(f'missing {f}; see data/README.md')
    return {json.loads(l)['id']: json.loads(l) for l in open(f) if l.strip()}

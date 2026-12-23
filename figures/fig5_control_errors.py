"""Manuscript Fig. 5: amplitude and phase error of the upper sideband of the best C and C+D controls and of the oracle C+D (fit on 0.7-1.6)
relative to model B, held-out frequencies, eps = 0.04. Markers: simulation (campaign 1, F- and h-extrapolated); lines: first-order theory.
Reads data/results_ampphase.csv, written by analysis/analysis_v2_ampphase.py from campaign-1 results (a copy of the file is in campaigns/c1/)."""
import csv
from common import *
f = os.path.join(DATA, 'results_ampphase.csv')
if not os.path.exists(f): f = os.path.join(REPO, 'campaigns', 'c1', 'results_ampphase.csv')
rows = [r for r in csv.DictReader(open(f))]
for r in rows:
    for k in ('w', 'eps', 'amp_pct', 'phase_deg', 'th_amp_pct', 'th_phase_deg'): r[k] = float(r[k])
COL = {'C': '#1f77b4', 'CD': '#d95f02', 'CDdense': TL}; LAB = {'C': 'C', 'CD': 'C+D', 'CDdense': 'oracle C+D'}
fig, ax = plt.subplots(1, 2, figsize=(9.0, 3.6))
for m in ('C', 'CD', 'CDdense'):
    pts = sorted({(r['w'], r['amp_pct'], r['phase_deg'], r['th_amp_pct'], r['th_phase_deg']) for r in rows if r['model'] == m and r['eps'] == 0.04 and r['side'] == 'up'})
    w = [p[0] for p in pts]
    for a, (i, j) in zip(ax, ((1, 3), (2, 4))):
        a.plot(w, [p[j] for p in pts], '-', color=COL[m], lw=1.3)
        a.plot(w, [p[i] for p in pts], 'o', color=COL[m], ms=5, label=LAB[m])
for a, lab in zip(ax, ('Amplitude error of upper sideband (%)', 'Phase error of upper sideband (°)')):
    a.grid(False); a.axhline(0, color=GR, lw=.8); a.set_xlabel('driving frequency ω'); a.set_ylabel(lab)
ax[0].legend(title='markers: simulation\nlines: first-order theory', title_fontsize=7.5, fontsize=8, frameon=False, loc='upper right')
fig.tight_layout(); save(fig, 'fig5_control_errors')

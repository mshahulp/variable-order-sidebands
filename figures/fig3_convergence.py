"""Manuscript Fig. 3: convergence of the sideband ratios at omega = 1.1 (alpha0 = 0.6, eps = 0.04, F = 0.005): main solver (core/vocaputo.py,
campaign-1 runs, h = 0.04, 0.02, 0.01) and the independent explicit solver (analysis/indep_solver2.py, h = 0.04 ... 0.005, T = 400).
The independent runs are cached in data/indep2_h<h>.npy and recomputed if missing (the h = 0.005 run takes a few minutes)."""
import os
from common import *
import vocaputo as vc, indep_solver2
w, Om = 1.1, 0.43; fr6 = [w, w - Om, w + Om, w - 2 * Om, w + 2 * Om, 2 * w]
rows = c1_rows()
def rat(t, x):
    _, c = vc.fit_harmonics(t, x, fr6, 200.0); return c[2] / c[0], c[1] / c[0]
main = {}
for h in (0.04, 0.02, 0.01):
    cc = np.array([complex(a, b) for a, b in rows[f'B_w1.1_e0.04_F0.005_h{h}']['fit200']['c']]); main[h] = (cc[2] / cc[0], cc[1] / cc[0])
ex = [(4 * main[0.01][i] - main[0.02][i]) / 3 for i in (0, 1)]
ind = {}
for h in (0.04, 0.02, 0.01, 0.005):
    f = os.path.join(DATA, f'indep2_h{h}.npy')
    if os.path.exists(f): t, x = np.load(f)
    else:
        t, x = indep_solver2.solve(h, 400.0); os.makedirs(DATA, exist_ok=True); np.save(f, np.vstack([t, x]))
    ind[h] = rat(t, x)
fig, ax = plt.subplots(1, 2, figsize=(7.4, 3.6), sharey=True)
for i, nm in enumerate(('upper sideband $c_{+1}/c_0$', 'lower sideband $c_{-1}/c_0$')):
    hs = np.array([0.04, 0.02, 0.01]); ax[i].loglog(hs, [abs(main[h][i] - ex[i]) / abs(ex[i]) * 100 for h in hs[:2]] + [np.nan], 'o-', color=BL, label='main solver (2nd order)')
    hs2 = np.array([0.04, 0.02, 0.01, 0.005]); ax[i].loglog(hs2, [abs(ind[h][i] - ex[i]) / abs(ex[i]) * 100 for h in hs2], 's-', color=OR, label='independent solver')
    hh = np.array([0.005, 0.04]); ax[i].loglog(hh, 0.02 * (hh / 0.01) ** 2, '--', color=GR, lw=1); ax[i].loglog(hh, 0.04 * (hh / 0.01), ':', color=GR, lw=1)
    ax[i].text(0.0052, 0.0055, 'slope 2', fontsize=7.5, color=GR); ax[i].text(0.0055, 0.03, 'slope 1', fontsize=7.5, color=GR)
    ax[i].set_title(nm, fontsize=9); ax[i].set_xlabel('step size h'); ax[i].set_xticks([0.005, 0.01, 0.02, 0.04]); ax[i].set_xticklabels(['0.005', '0.01', '0.02', '0.04']); ax[i].minorticks_off()
ax[0].set_ylabel('relative difference to\nextrapolated main solver (%)'); ax[0].legend(fontsize=7.5, frameon=False, loc='lower right')
fig.tight_layout(); save(fig, 'fig3_convergence')

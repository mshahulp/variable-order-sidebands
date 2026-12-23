"""Manuscript Fig. 4: spectrum of the long-time response of model B (campaign 1, h = 0.01, 31-frequency lattice fit from t = 200)
against the nonlinear Hill system (core/hb_nl.py), alpha0 = 0.6, delta = 0.2, eps = 0.04, Omega = 0.43, omega = 1.1, F = 0.005."""
from common import *
import hb_nl
rows = c1_rows(); w, Om = 1.1, 0.43
r = rows['B_w1.1_e0.04_F0.005_h0.01']; fl = r['fitL200']; fr = fl['freqs']; cs = [complex(a, b) for a, b in fl['c']]
K, M = 3, 6
c, ok, res = hb_nl.solve(w, Om, 0.6, 0.2, 0.04, 0.005, K=K, M=M)
hill = {}
for k in range(0, 4):
    for m in range(-M, M + 1):
        f = k * w + m * Om
        if f > 1e-9: hill[round(f, 9)] = hill.get(round(f, 9), 0) + 2 * c[K + k, M + m]   # sum over coincident lattice points (physical amplitude)
fig, ax = plt.subplots(2, 1, figsize=(7.2, 5.6), sharex=True, gridspec_kw={'height_ratios': [2.2, 1]})
f_sim = np.array(fr); a_sim = np.abs(cs)
ax[0].vlines(f_sim, 1e-9, a_sim, color=BL, lw=1.6, alpha=.9)
ax[0].plot(f_sim, a_sim, 'o', color=BL, ms=4.5, label='simulation (model B, h = 0.01, fit of 31 lattice frequencies)')
hf = np.array(sorted(hill)); ha = np.array([abs(hill[x]) for x in hf])
ax[0].plot(hf, ha, 'x', color=OR, ms=5, label='nonlinear Hill system, Eq. (5)')
ax[0].set_yscale('log'); ax[0].set_ylim(1e-9, 3e-2); ax[0].set_ylabel('amplitude of $u$ component'); ax[0].legend(loc='upper right', fontsize=8, frameon=False)
for f, l in ((w, 'ω'), (w - Om, 'ω−Ω'), (w + Om, 'ω+Ω'), (2 * w, '2ω'), (w - 2 * Om, 'ω−2Ω'), (w + 2 * Om, 'ω+2Ω')):
    ax[0].annotate(l, (f, np.interp(f, f_sim, a_sim) * 2.2), ha='center', fontsize=7.5, color=GR)
d = []
for f, a in zip(f_sim, cs):
    j = np.argmin(abs(hf - f))
    if abs(hf[j] - f) < 1e-6 and abs(hill[hf[j]]) > 1e-8: d.append((f, abs(a - hill[hf[j]]) / abs(hill[hf[j]])))
d = np.array(d); ax[1].semilogy(d[:, 0], d[:, 1] * 100, 'o', color=RD, ms=4); ax[1].set_ylabel('relative\ndifference (%)'); ax[1].set_xlabel('frequency')
fig.tight_layout(); save(fig, 'fig4_spectrum')

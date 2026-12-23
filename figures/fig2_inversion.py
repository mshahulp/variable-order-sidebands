"""Manuscript Fig. 2: inversion of the modulation depth (Theorem 4) from the simulated spectra of campaign 1
(alpha0 = 0.6, delta = 0.2, Omega = 0.43, eps = 0.04), model B and the best C+D control. Estimator and extrapolation rules as in analysis/inversion_c1.py
(F-extrapolation 2 r(0.0025) - r(0.005), then second-order h-extrapolation from h = 0.02, 0.01)."""
from common import *
OM = 0.43; HELD = [0.7, 0.9, 1.1, 1.4, 1.6]; EPS = 0.04
rows = c1_rows()
def coefs(r, fit): return np.array([complex(a, b) for a, b in r[fit]['c']])
def est(model, w, eps, fit='fit200', allh=(0.04, 0.02, 0.01)):
    def val(F, h, idx): return coefs(rows[f"{model}_w{w}_e{eps}_F{F}_h{h}"], fit)[idx]
    out = {}
    for name, f in [('q', lambda F, h: val(F, h, 0) / F), ('up', lambda F, h: val(F, h, 2) / val(F, h, 0)), ('lo', lambda F, h: val(F, h, 1) / val(F, h, 0))]:
        rF = {h: 2 * f(0.0025, h) - f(0.005, h) for h in allh}
        out[name] = (4 * rF[0.01] - rF[0.02]) / 3
    return out
def invert(e, w):
    A = 1 / e['q']; a0 = (2 / np.pi) * np.arctan2(A.imag, A.real - 2 + w ** 2); d = A.imag / (w ** a0 * np.sin(np.pi * a0 / 2))
    G = d * (1j * w) ** a0 * np.log(1j * w); Ap = lambda nu: 2 - nu ** 2 + d * (1j * nu) ** a0
    return a0, d, 2 * Ap(w + OM) * e['up'] / (1j * G), -2 * Ap(w - OM) * e['lo'] / (1j * G)
R = {m: [invert(est(m, w, EPS), w) for w in HELD] for m in ('B', 'CD')}
fig, ax = plt.subplots(1, 2, figsize=(7.4, 3.5))
for m, col, lab, mk in (('B', BL, 'model B', 'o'), ('CD', OR, 'best C+D control', 's')):
    ax[0].plot(HELD, [x[2].real for x in R[m]], mk + '-', color=col, label=lab + ' (+)')
    ax[0].plot(HELD, [x[3].real for x in R[m]], mk + '--', color=col, mfc='none', label=lab + ' (−)')
    ax[1].plot(HELD, [x[2].imag * 1e3 for x in R[m]], mk + '-', color=col, label=lab + ' (+)')
    ax[1].plot(HELD, [x[3].imag * 1e3 for x in R[m]], mk + '--', color=col, mfc='none', label=lab + ' (−)')
ax[0].axhline(EPS, color=GR, lw=.8); ax[0].set_ylim(0.036, 0.044); ax[0].set_ylabel('Re $\\varepsilon_{est}$')
ax[1].axhline(0, color=GR, lw=.8); ax[1].set_ylabel('Im $\\varepsilon_{est}$ (×10⁻³)')
for a in ax: a.set_xlabel('driving frequency ω')
ax[0].legend(fontsize=7, frameon=False, ncol=1, loc='lower left')
fig.tight_layout(); save(fig, 'fig2_inversion')

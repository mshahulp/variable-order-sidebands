"""T2 Hill-type system and T3 first-order sidebands for the linearised problem."""
import numpy as np
from scipy.special import iv


def hill(w, Om, a0, d, eps, F=1.0, N=8):
    """Solve for c_n, n=-N..N, nu_n = w + n*Om. Returns dict n -> c_n (coefficient of e^{i nu_n t},
    real solution u = sum_n c_n e^{i nu_n t} + c.c.)."""
    ns = np.arange(-N, N + 1)
    nu = w + ns * Om
    M = np.zeros((len(ns), len(ns)), dtype=complex)
    for r, n in enumerate(ns):
        M[r, r] += 2 - nu[r] ** 2
        for c, m in enumerate(ns):
            k = n - m
            L = np.log(1j * nu[c]) if nu[c] != 0 else 0.0
            M[r, c] += d * (1j * nu[c]) ** a0 * (-1j) ** k * iv(k, eps * L)
    rhs = np.zeros(len(ns), dtype=complex)
    rhs[N] = F / 2
    c = np.linalg.solve(M, rhs)
    return dict(zip(ns.tolist(), c))


def A(nu, a0, d):
    return 2 - nu ** 2 + d * (1j * nu) ** a0


def t3_ratios(w, Om, a0, d, eps):
    L = np.log(1j * w)
    pref = 1j * d * eps * L * (1j * w) ** a0 / 2
    return pref / A(w + Om, a0, d), -pref / A(w - Om, a0, d)   # (upper c_{+1}/c_0, lower c_{-1}/c_0)

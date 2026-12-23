"""[v2: rounding fix in _cell_weights; see README] Full-history solver for
    x'' + delta * D^{alpha(t)} x - x + x^3 = F cos(omega t) + (optional control terms)
with D^{alpha(t)} x(t) = 1/Gamma(1-alpha(t)) * int_0^t (t-s)^(-alpha(t)) x'(s) ds.

Scheme: uniform grid t_n = n h. Velocity v = x' is piecewise linear on cells; the singular
kernel (evaluated at the CURRENT order alpha(t_{n+1})) is integrated exactly over each cell.
Time stepping is trapezoidal (second order for smooth data):
    x_{n+1} = x_n + h/2 (v_n + v_{n+1})
    v_{n+1} = v_n + h/2 (a_n + a_{n+1})
with a = F cos(w t) - delta*M + x - x^3, M the memory term, which is linear in v_{n+1}
through the last cell. The scalar equation for v_{n+1} is solved by Newton iteration.
Cost is O(N^2); the full velocity history is kept.
"""
import numpy as np
from numba import njit
from math import gamma, pow as mpow, cos, sin


@njit(cache=True, fastmath=False)
def _cell_weights(tau, tj, h, p):
    """Weights (w0, w1) such that int_{tj}^{tj+h} (tau-s)^(p-1) v(s) ds ~ w0 v_j + w1 v_{j+1}
    for v linear on the cell. p = 1 - alpha. Requires tau >= tj + h."""
    a = tau - tj            # distance to left end
    b = tau - tj - h        # distance to right end (>= 0)
    ap = mpow(a, p)
    if b < 1e-9 * h:
        b = 0.0   # snap rounding noise: last cell has b == 0 exactly
    bp = mpow(b, p) if b > 0.0 else 0.0
    I0 = (ap - bp) / p
    ap1 = ap * a
    bp1 = bp * b
    # int (s - tj) (tau-s)^(p-1) ds = a*I0 - (a^(p+1) - b^(p+1))/(p+1)
    I1 = a * I0 - (ap1 - bp1) / (p + 1.0)
    w1 = I1 / h
    w0 = I0 - w1
    return w0, w1


@njit(cache=True)
def memory_term(v, n_end, h, alpha):
    """Caputo-type integral at t = n_end*h using v[0..n_end] (all known), order alpha."""
    p = 1.0 - alpha
    tau = n_end * h
    s = 0.0
    for j in range(n_end):
        w0, w1 = _cell_weights(tau, j * h, h, p)
        s += w0 * v[j] + w1 * v[j + 1]
    return s / gamma(1.0 - alpha)


@njit(cache=True)
def solve(h, nsteps, delta, alpha0, eps, Om, F, w, x0, v0,
          kC_a, kC_b, dmod_amp, dmod_phase, alpha_mod_on):
    """Integrate model B (alpha_mod_on=1) or controls.

    Controls (all acting on u = x-1):
      C: + eps*sin(Om t)*(kC_a*u + kC_b*u')   added to LHS
      D: delta(t) = delta*(1 + dmod_amp*sin(Om t + dmod_phase)) multiplying the memory term
    Order: alpha(t) = alpha0 + alpha_mod_on*eps*sin(Om t).
    Returns t, x, v.
    """
    x = np.zeros(nsteps + 1)
    v = np.zeros(nsteps + 1)
    x[0] = x0
    v[0] = v0

    # initial acceleration at t=0 (memory integral is zero)
    t0 = 0.0
    u = x[0] - 1.0
    a_prev = (F * cos(w * t0) - kC_a * eps * sin(Om * t0) * u
              - kC_b * eps * sin(Om * t0) * v[0] + x[0] - x[0] ** 3)
    for n in range(nsteps):
        tn1 = (n + 1) * h
        al = alpha0 + alpha_mod_on * eps * sin(Om * tn1)
        p = 1.0 - al
        g = gamma(1.0 - al)
        # history part: cells 0..n-1 fully known; last cell [t_n, t_{n+1}] depends on v_{n+1}
        H = 0.0
        for j in range(n):
            w0, w1 = _cell_weights(tn1, j * h, h, p)
            H += w0 * v[j] + w1 * v[j + 1]
        wl0, wl1 = _cell_weights(tn1, n * h, h, p)
        H += wl0 * v[n]
        H /= g
        wl = wl1 / g           # M = H + wl * v_{n+1}
        dl = delta * (1.0 + dmod_amp * sin(Om * tn1 + dmod_phase))
        s = sin(Om * tn1)
        Fc = F * cos(w * tn1)
        vn = v[n]
        xn = x[n]
        # Newton on f(V) = V - vn - h/2 (a_prev + a(V)) = 0
        V = vn + h * a_prev
        for _ in range(30):
            X = xn + 0.5 * h * (vn + V)
            uu = X - 1.0
            M = H + wl * V
            a = Fc - dl * M - kC_a * eps * s * uu - kC_b * eps * s * V + X - X ** 3
            f = V - vn - 0.5 * h * (a_prev + a)
            dX = 0.5 * h
            da = -dl * wl - kC_a * eps * s * dX - kC_b * eps * s + dX - 3.0 * X * X * dX
            df = 1.0 - 0.5 * h * da
            dV = f / df
            V -= dV
            if abs(dV) < 1e-15 * (1.0 + abs(V)):
                break
        X = xn + 0.5 * h * (vn + V)
        uu = X - 1.0
        M = H + wl * V
        a_prev = Fc - dl * M - kC_a * eps * s * uu - kC_b * eps * s * V + X - X ** 3
        v[n + 1] = V
        x[n + 1] = X
    t = np.arange(nsteps + 1) * h
    return t, x, v


def run(h, T, delta=0.2, alpha0=0.6, eps=0.0, Om=0.43, F=0.005, w=1.0,
        x0=1.0, v0=0.0, kC=(0.0, 0.0), dmod=(0.0, 0.0), order_mod=True):
    n = int(round(T / h))
    return solve(h, n, delta, alpha0, eps, Om, F, w, x0, v0,
                 kC[0], kC[1], dmod[0], dmod[1], 1.0 if order_mod else 0.0)


def fit_harmonics(t, y, freqs, t_start, t_end=None):
    """Least-squares fit y ~ c0 + sum_k [a_k cos(f_k t) + b_k sin(f_k t)] on window.
    Returns intercept and complex amplitudes c_k such that the k-th term is Re(c_k e^{i f_k t}),
    i.e. c_k = a_k - i b_k."""
    m = (t >= t_start) & ((t <= t_end) if t_end is not None else True)
    tt = t[m]
    cols = [np.ones_like(tt)]
    for f in freqs:
        cols += [np.cos(f * tt), np.sin(f * tt)]
    A = np.column_stack(cols)
    coef, *_ = np.linalg.lstsq(A, y[m], rcond=None)
    c = np.array([coef[1 + 2 * k] - 1j * coef[2 + 2 * k] for k in range(len(freqs))])
    return coef[0], c

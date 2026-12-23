"""Independent solver, version 2 (consistent at t_n): explicit Stormer-Verlet in time,
memory by exact-kernel L1 (x piecewise linear). No code shared with vocaputo.py."""
import numpy as np, sys
from math import gamma
def solve(h, T, delta=0.2, a0=0.6, eps=0.04, Om=0.43, F=0.005, w=1.1):
    N = int(round(T/h)); t = np.arange(N+1)*h
    x = np.empty(N+1); x[0] = 1.0; vb = np.empty(N)
    acc = lambda xx, tt, M: F*np.cos(w*tt) - delta*M + xx - xx**3
    x[1] = x[0] + 0.5*h*h*acc(x[0], 0.0, 0.0); vb[0] = (x[1]-x[0])/h
    for n in range(1, N):
        al = a0 + eps*np.sin(Om*t[n]); p = 1.0-al
        a = t[n] - t[:n]; b = a - h
        bp = np.where(b > 1e-12, np.abs(b)**p, 0.0)
        M = np.dot(vb[:n], a**p - bp)/gamma(2.0-al)
        x[n+1] = 2*x[n] - x[n-1] + h*h*acc(x[n], t[n], M)
        vb[n] = (x[n+1]-x[n])/h
    return t, x
if __name__ == "__main__":
    h = float(sys.argv[1]); t, x = solve(h, 400.0); np.save(f"indep2_h{h}.npy", np.vstack([t, x]))

"""Controls A-D: calibration (first-order sideband coefficients) and simulation check."""
import json, time, sys
import numpy as np
from scipy.optimize import least_squares
import vocaputo as vc

a0, d, Om = 0.6, 0.2, 0.43


def L(w): return np.log(1j * w)
def GD(w): return d * (1j * w) ** a0
def GB(w): return GD(w) * L(w)
def A(nu): return 2 - nu ** 2 + d * (1j * nu) ** a0


def sb_B(w): return GB(w) / (2j), -GB(w) / (2j)
def sb_C(w, p): a, b = p; G = a + 1j * b * w; return G / (2j), -G / (2j)
def sb_D(w, p): s, c = p; G = GD(w); return (s / (2j) + c / 2) * G, (-s / (2j) + c / 2) * G
def sb(kind, w, p):
    if kind == 'C': return sb_C(w, p)
    if kind == 'D': return sb_D(w, p)
    U1, L1 = sb_C(w, p[:2]); U2, L2 = sb_D(w, p[2:]); return U1 + U2, L1 + L2


NP = {'C': 2, 'D': 2, 'CD': 4}


def resid(kind, ws, p):
    r = []
    for w in ws:
        Ub, Lb = sb_B(w); U, Lo = sb(kind, w, p)
        r += [(U - Ub) / abs(Ub), (Lo - Lb) / abs(Lb)]
    r = np.array(r)
    return np.concatenate([r.real, r.imag])


def calibrate(kind, ws, nseed=20):
    best = None
    for seed in range(nseed):
        p0 = np.random.default_rng(seed).normal(size=NP[kind])
        r = least_squares(lambda p: resid(kind, ws, p), p0)
        if best is None or r.cost < best.cost:
            best = r
    return best.x


def predict(kind, w, eps, p):
    """first-order c_{+-1}/c_0 for a model."""
    if kind == 'B':
        U, Lo = sb_B(w)
    else:
        U, Lo = sb(kind, w, p)
    return -eps * U / A(w + Om), -eps * Lo / A(w - Om)


def simulate(kind, w, eps, p, h=0.02, T=400.0, F=0.005):
    if kind == 'B':
        return vc.run(h, T, eps=eps, F=F, w=w, alpha0=a0, delta=d, Om=Om, order_mod=True)
    if kind == 'C':
        return vc.run(h, T, eps=eps, F=F, w=w, kC=(p[0], p[1]), order_mod=False)
    if kind == 'D':
        s, c = p
        amp, ph = eps * np.hypot(s, c), np.arctan2(c, s)       # amp*sin(Om t+ph) = eps(s sin + c cos)
        return vc.run(h, T, eps=0.0, F=F, w=w, dmod=(amp, ph), order_mod=False)
    if kind == 'CD':
        s, c = p[2], p[3]
        amp, ph = eps * np.hypot(s, c), np.arctan2(c, s)
        return vc.run(h, T, eps=eps, F=F, w=w, kC=(p[0], p[1]), dmod=(amp, ph), order_mod=False)


def measure(t, x, w):
    freqs = [w, w - Om, w + Om, w - 2 * Om, w + 2 * Om, 2 * w]
    icpt, c = vc.fit_harmonics(t, x, freqs, 200.0)
    return c[2] / c[0], c[1] / c[0]       # upper, lower


if __name__ == '__main__':
    dev = [0.8, 1.0, 1.2]
    params = {
        'C': calibrate('C', [1.0]),
        'D': np.array([0.5, 0.3]),            # arbitrary non-trivial D, to test machinery
        'CD': calibrate('CD', dev),
    }
    print("calibrated parameters:")
    for k, v in params.items():
        print(f"  {k}: {np.round(v, 5)}")
    json.dump({k: list(map(float, v)) for k, v in params.items()},
              open('ctrl_params.json', 'w'), indent=1)

    eps = 0.02
    print(f"\nsimulated vs first-order sidebands (eps={eps}, F=0.005, h=0.02, T=400)")
    for w in [1.0, 0.7]:
        for kind in ['B', 'C', 'D', 'CD']:
            p = params.get(kind)
            t0 = time.time()
            t, x, v = simulate(kind, w, eps, p)
            up, lo = measure(t, x, w)
            pu, pl = predict(kind, w, eps, p)
            eu = abs(up - pu) / abs(pu); el = abs(lo - pl) / abs(pl)
            print(f"w={w} {kind:2s} upper sim {up:.4e} pred {pu:.4e} relerr {eu:.3%} | "
                  f"lower sim {lo:.4e} pred {pl:.4e} relerr {el:.3%} ({time.time()-t0:.0f}s)")

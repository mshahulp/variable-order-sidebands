"""Corollary 1 and the finite-frequency mismatch (first order, alpha0 = 0.6, delta = 0.2 unless changed).
(a) Phi(w1,w2) = det [[1,0,X1,R1],[1,0,X2,R2],[0,w1,Y1,I1],[0,w2,Y2,I2]],  X+iY = G_D(w) = delta (iw)^a0,  R+iI = G_B(w) = G_D(w) log(iw).
    Prints Phi at sample pairs and the minimum/maximum of Phi on a 271 x 271 grid over [0.3, 3] (w1 != w2 excluded).
(b) Minimal residual of G_B over span{1, i w, G_D} with real coefficients at N equally spaced frequencies, in two norms: set-wide relative norm (text of Section 5.1) and pointwise-relative RMS (Theorem 3)."""
import numpy as np
def Gs(w, a0=0.6, d=0.2):
    GD = d * (1j * w) ** a0; return GD, GD * np.log(1j * w)
def Phi(w1, w2, a0=0.6, d=0.2):
    (D1, B1), (D2, B2) = Gs(w1, a0, d), Gs(w2, a0, d)
    M = np.array([[1, 0, D1.real, B1.real], [1, 0, D2.real, B2.real], [0, w1, D1.imag, B1.imag], [0, w2, D2.imag, B2.imag]])
    return np.linalg.det(M)
def min_set_norm(ws, a0=0.6, d=0.2):
    """Minimal ||G_B - (a + i b w + (s +- i c) G_D)||_2 / ||G_B||_2 over the frequency set (set-wide relative norm; the values quoted in the text for finite sets)."""
    ws = np.asarray(ws, float); GD, GB = Gs(ws, a0, d)
    cols = [np.ones_like(ws) + 0j, 1j * ws, GD]
    A = np.column_stack([np.concatenate([c.real, c.imag]) for c in cols]); y = np.concatenate([GB.real, GB.imag])
    p, *_ = np.linalg.lstsq(A, y, rcond=None); return np.linalg.norm(y - A @ p) / np.linalg.norm(y)
def min_rel_rms(ws, a0=0.6, d=0.2):
    """Same, with pointwise-relative weights 1/|G_B(w)| (the norm of Theorem 3 and Fig. 1)."""
    ws = np.asarray(ws, float); GD, GB = Gs(ws, a0, d); wt = 1 / np.abs(GB)
    cols = [np.ones_like(ws) + 0j, 1j * ws, GD]
    A = np.column_stack([np.concatenate([(c * wt).real, (c * wt).imag]) for c in cols]); y = np.concatenate([(GB * wt).real, (GB * wt).imag])
    p, *_ = np.linalg.lstsq(A, y, rcond=None); r = y - A @ p
    return np.sqrt(np.sum(r ** 2) / len(ws))
if __name__ == '__main__':
    for w1, w2 in ((0.9, 1.1), (0.8, 1.2), (0.7, 1.6)): print(f'Phi({w1},{w2}) = {Phi(w1, w2):.3e}')
    g = np.linspace(0.3, 3.0, 271); P = np.array([[Phi(a, b) if abs(a - b) > 1e-9 else np.nan for b in g] for a in g])
    print(f'grid 271x271 on [0.3,3]: min Phi {np.nanmin(P):.3e}, max Phi {np.nanmax(P):.3e}  ->  {"no sign change" if np.nanmax(P) < 0 or np.nanmin(P) > 0 else "SIGN CHANGE"}')
    for a0 in (0.6, 0.8):
        for lo, hi in ((0.7, 1.6), (0.9, 1.1)):
            print(f'a0={a0} [{lo},{hi}] N=2,3,5,9: set-wide ' + ' '.join(f'{100 * min_set_norm(np.linspace(lo, hi, N), a0):.2f}%' for N in (2, 3, 5, 9))
                  + ' | pointwise-relative ' + ' '.join(f'{100 * min_rel_rms(np.linspace(lo, hi, N), a0):.2f}%' for N in (2, 3, 5, 9)))

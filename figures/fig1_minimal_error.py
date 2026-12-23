"""Manuscript Fig. 1: minimal relative RMS error of the best C+D control against the width of the calibration interval,
alpha0 = 0.2, 0.4, 0.6, 0.8 (delta = 0.2). Gauss-Legendre quadrature, weighted least squares over span{1, i w, G_D} with real coefficients (Theorem 3)."""
import numpy as np
from numpy.polynomial.legendre import leggauss
from common import *

def setup(lo, hi, n=400):
    x, w = leggauss(n); return 0.5 * (hi - lo) * x + 0.5 * (hi + lo), w * 0.5 * (hi - lo)

def minimal_error(a0, lo, hi, d=0.2):
    om, w = setup(lo, hi)
    GB = d * (1j * om) ** a0 * np.log(1j * om); GD = d * (1j * om) ** a0
    wt = np.sqrt(w) / np.abs(GB)
    cols = [np.concatenate([(f * wt).real, (f * wt).imag]) for f in (np.ones_like(om) + 0j, 1j * om, GD)]
    M = np.array(cols).T; b = np.concatenate([(GB * wt).real, (GB * wt).imag])
    U, s, Vt = np.linalg.svd(M, full_matrices=False)
    coef = Vt.T @ ((U.T @ b) / s)
    return np.sqrt(np.sum((b - M @ coef) ** 2) / np.sum(w))

INTS = [(0.95, 1.05), (0.9, 1.1), (0.8, 1.2), (0.7, 1.6), (0.5, 2.0), (0.2, 5.0)]
LABELS = ['±0.05', '±0.1', '±0.2', '[0.7,1.6]', '[0.5,2]', '[0.2,5]']
if __name__ == '__main__':
    cols = ['#4e79a7', '#f28e2b', '#59a14f', '#b07aa1']
    fig, ax = plt.subplots(figsize=(5.2, 3.6))
    for a0, c in zip((0.2, 0.4, 0.6, 0.8), cols):
        y = [100 * minimal_error(a0, lo, hi) for lo, hi in INTS]
        ax.semilogy(range(len(INTS)), y, 'o-', color=c, label=f'α₀={a0}')
        print(f'alpha0={a0}:', ' '.join(f'{v:.2f}' for v in y))
    ax.set_xticks(range(len(INTS))); ax.set_xticklabels(LABELS, fontsize=7.5)
    ax.set_xlabel('calibration interval around ω=1 (then wider)'); ax.set_ylabel('minimal RMS sideband error of C+D (%)')
    ax.legend(frameon=False, fontsize=8, loc='upper left'); ax.grid(False)
    fig.tight_layout(); save(fig, 'fig1_minimal_error')

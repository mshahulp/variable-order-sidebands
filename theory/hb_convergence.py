"""Item 2 (exploratory): is the harmonic-balance reference itself converged at omega=1.4, F=0.05?
(a) eps=0: k=1,2,3 harmonics for K=5,7,9,11,13.  (b) eps=0.04: sideband ratios up/lo for several (K,M).
(c) sensitivity: change of the sideband ratios when the carrier is perturbed by relative 1e-3 through a small change of the
cubic coefficient (a stand-in for a carrier error of the size seen in R4, Z-group)."""
import numpy as np, hb_nl, warnings; warnings.filterwarnings('ignore')
a0,d,Om=0.6,0.2,0.43
print("(a) eps=0, F=0.05: |2c_k| for k=1,2,3 ; residual")
for w in (1.4,1.1):
    base=None
    for K in (5,7,9,11,13):
        c,ok,res=hb_nl.solve(w,Om,a0,d,0.0,0.05,K=K,M=1)
        H=[2*c[K+k,1] for k in (1,2,3)]
        if base is None: base=H
        print(f" w={w} K={K}: H1={H[0]:.10f} dH1_vs_K5={abs(H[0]-base[0]):.1e} |H2|={abs(H[1]):.3e} |H3|={abs(H[2]):.3e} res={res:.1e} ok={ok}")
print("(b) eps=0.04, F=0.05, w=1.4: ratios up, lo")
ref=None
for K,M in ((5,10),(7,10),(5,14),(7,14),(9,14),(9,18)):
    c,ok,res=hb_nl.solve(1.4,Om,a0,d,0.04,0.05,K=K,M=M)
    up=c[K+1,M+1]/c[K+1,M]; lo=c[K+1,M-1]/c[K+1,M]
    if ref is None: ref=(up,lo)
    print(f" K={K} M={M}: up={up:.8f} lo={lo:.8f}  rel. change vs (5,10): {abs(up-ref[0])/abs(ref[0]):.1e} {abs(lo-ref[1])/abs(ref[1]):.1e}  res={res:.1e} ok={ok}")

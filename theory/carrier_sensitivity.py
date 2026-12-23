"""Exploratory: sensitivity of the Hill sideband ratios to a small shift of the carrier (via a shift of omega) at w=1.4, F=0.05.
Gives d ln|ratio| / d ln|carrier| along this one-parameter family; used only to ask whether a carrier error of ~1e-3 could produce a 0.3-0.5% sideband error."""
import numpy as np, hb_nl, warnings; warnings.filterwarnings('ignore')
a0,d,Om,eps,F=0.6,0.2,0.43,0.04,0.05
def get(w):
    K,M=5,10; c,ok,res=hb_nl.solve(w,Om,a0,d,eps,F,K=K,M=M)
    return abs(c[K+1,M]), c[K+1,M+1]/c[K+1,M], c[K+1,M-1]/c[K+1,M]
for w0 in (1.4,1.1):
    A0,u0,l0=get(w0)
    for dw in (1e-3,3e-3):
        A1,u1,l1=get(w0*(1+dw)); 
        dA=abs(A1-A0)/A0
        print(f"w={w0} dw/w={dw}: carrier rel change {dA:.2e}; ratio rel change up {abs(u1-u0)/abs(u0):.2e} lo {abs(l1-l0)/abs(l0):.2e}; sensitivity up {abs(u1-u0)/abs(u0)/dA:.2f} lo {abs(l1-l0)/abs(l0)/dA:.2f}")

"""Control calibration for arbitrary (alpha0, delta): same definitions as ctrl_pipeline.py."""
import numpy as np
from scipy.optimize import least_squares
def make(a0,d):
    L=lambda w: np.log(1j*w); GD=lambda w: d*(1j*w)**a0; GB=lambda w: GD(w)*L(w)
    A=lambda nu: 2-nu**2+d*(1j*nu)**a0
    def sbB(w): return GB(w)/(2j), -GB(w)/(2j)
    def sbC(w,p): G=p[0]+1j*p[1]*w; return G/(2j), -G/(2j)
    def sbD(w,p): s,c=p; G=GD(w); return (s/(2j)+c/2)*G, (-s/(2j)+c/2)*G
    def sb(kind,w,p):
        if kind=='C': return sbC(w,p)
        U1,L1=sbC(w,p[:2]); U2,L2=sbD(w,p[2:]); return U1+U2,L1+L2
    def resid(kind,ws,p):
        r=[]
        for w in ws:
            Ub,Lb=sbB(w); U,Lo=sb(kind,w,p); r+=[(U-Ub)/abs(Ub),(Lo-Lb)/abs(Lb)]
        r=np.array(r); return np.concatenate([r.real,r.imag])
    NP={'C':2,'CD':4}
    def calibrate(kind,ws,nseed=20):
        best=None
        for seed in range(nseed):
            p0=np.random.default_rng(seed).normal(size=NP[kind])
            r=least_squares(lambda p: resid(kind,ws,p),p0)
            if best is None or r.cost<best.cost: best=r
        return best.x
    return dict(calibrate=calibrate,sb=sb,sbB=sbB,A=A)

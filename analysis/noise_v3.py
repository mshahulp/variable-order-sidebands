"""EXPLORATORY (not pre-registered): noise and parameter-uncertainty Monte Carlo for the inversion (comments 16-18).
Synthetic long-time signals from the linear Hill system (model B) and from C+D (first-order sideband scaling), eps=0.04, F=0.005.
Noise: white or AR(1) (rho=0.9, same marginal SD). Window t in [200,800], dt=0.1. Joint inversion alpha0, delta, eps from fitted harmonics.
C+D: real (a,b,s) least-squares to G_B at omega=0.8,1.0,1.2 (approximation of the frozen calibration)."""
import sys, numpy as np
import os; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','core'))
import hill
import os
Om,F,eps=float(os.environ.get('OM','0.43')),0.005,0.04
HELD=[0.7,0.9,1.1,1.4,1.6]
rng=np.random.default_rng(20261213)
def GD(w,a0,d): return d*(1j*w)**a0
def GB(w,a0,d): return GD(w,a0,d)*np.log(1j*w)
def A(nu,a0,d): return 2-nu**2+d*(1j*nu)**a0
def calibrate(a0,d):
    ws=np.array([0.8,1.0,1.2]); G=GB(ws,a0,d)
    M=np.column_stack([np.ones(3,complex),1j*ws,GD(ws,a0,d)])
    Mr=np.vstack([M.real,M.imag]); y=np.concatenate([G.real,G.imag])
    return np.linalg.lstsq(Mr,y,rcond=None)[0]
def coefs(w,a0,d,model,p):
    H=hill.hill(w,Om,a0,d,eps,F=F,N=10); c={n:2*H[n] for n in range(-4,5)}
    if model=='CD':
        G=p[0]+1j*p[1]*w+p[2]*GD(w,a0,d); Gb=GB(w,a0,d)
        c[1]=c[1]*G/Gb; c[-1]=c[-1]*G/Gb   # sidebands antisymmetric in both: U/Ub=Lo/Lb=G/Gb
    return c
def design(w,t):
    fr=[w,w-Om,w+Om,w-2*Om,w+2*Om,2*w]; cols=[np.ones_like(t)]
    for f in fr: cols+=[np.cos(f*t),np.sin(f*t)]
    return np.column_stack(cols)
def invert(c0,cup,w):
    q=c0/F; Aq=1/q
    a0=(2/np.pi)*np.arctan2(Aq.imag,Aq.real-2+w**2); d=Aq.imag/(w**a0*np.sin(np.pi*a0/2))
    G=d*(1j*w)**a0*np.log(1j*w)
    return a0,d,2*A(w+Om,a0,d)*(cup/c0)/(1j*G)
def noise(n,s,kind):
    z=rng.standard_normal(n)
    if kind=='white': return s*z
    r=0.9; x=np.empty(n); x[0]=z[0]
    for i in range(1,n): x[i]=r*x[i-1]+np.sqrt(1-r*r)*z[i]
    return s*x
t=200.0+np.arange(int(os.environ.get('NW','6000')))*0.1
SETS=[(0.6,0.2),(0.4,0.2),(0.6,0.5),(0.8,0.2)]
NSR=[1e-3,1e-2]; NREAL=200
out=[]
print("set | omega | noise | nsr | SD alpha0 | SD delta | SD Re eps | SD Im eps | B mean Im | CD Im(noise-free) | separation z=|CD Im - B Im|/SD(Im)")
for a0,d in SETS:
    p=calibrate(a0,d)
    for w in HELD:
        M=design(w,t); pinv=np.linalg.pinv(M)
        cB=coefs(w,a0,d,'B',p); cC=coefs(w,a0,d,'CD',p)
        yB=1.0+sum(np.real(cB[n]*np.exp(1j*(w+n*Om)*t)) for n in range(-4,5))
        yC=1.0+sum(np.real(cC[n]*np.exp(1j*(w+n*Om)*t)) for n in range(-4,5))
        carrier=abs(cB[0])
        # noise-free CD estimate from fit of the noise-free signal
        def est(y):
            k=pinv@y; c=np.array([k[1+2*j]-1j*k[2+2*j] for j in range(6)])
            return invert(c[0],c[2],w)
        _,_,eCD=est(yC); _,_,eB0=est(yB)
        for kind in ['white','ar1']:
            for nsr in NSR:
                R=np.array([est(yB+noise(len(t),nsr*carrier,kind)) for _ in range(NREAL)])
                a=R[:,0].real; dd=R[:,1].real; e=R[:,2]
                sdIm=e.imag.std()
                print(f"({a0},{d}) | {w} | {kind} | {nsr:.0e} | {a.std():.5f} | {dd.std():.5f} | {e.real.std():.5f} | {sdIm:.5f} | {e.imag.mean():+.5f} | {eCD.imag:+.5f} | {abs(eCD.imag-e.imag.mean())/sdIm:.2f}")

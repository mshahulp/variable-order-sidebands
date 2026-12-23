"""Neumann-series solvability and first-order remainder bound for the linear Hill system, Eq.(4).
Double precision (not interval arithmetic). Bounds use |I_k(z)| <= I_k(|z|)."""
import numpy as np, sys
from scipy.special import iv
def setup(a0,dl,w,Om,eps,Mb):
    ms=np.arange(-Mb,Mb+1); nu=w+ms*Om
    ipow=np.where(nu==0,0,np.abs(nu)**a0*np.exp(1j*np.pi*a0/2*np.sign(nu)))
    L=np.where(nu==0,0,np.log(np.abs(np.where(nu==0,1,nu)))+1j*np.pi/2*np.sign(nu))
    A=2-nu**2+dl*ipow
    return ms,nu,ipow,L,A
def Kmat(a0,dl,w,Om,eps,Mb):
    ms,nu,ipow,L,A=setup(a0,dl,w,Om,eps,Mb)
    n=len(ms); K=np.zeros((n,n),complex); Kabs=np.zeros((n,n))
    for jj in range(n):
        z=eps*L[jj]; za=abs(z)
        for mm in range(n):
            k=ms[mm]-ms[jj]
            if k==0: K[mm,jj]=dl*ipow[jj]*(iv(0,z)-1); Kabs[mm,jj]=dl*abs(ipow[jj])*(iv(0,za)-1)
            else: K[mm,jj]=dl*ipow[jj]*(-1j)**k*iv(abs(k),z); Kabs[mm,jj]=dl*abs(ipow[jj])*iv(abs(k),za)
    return ms,nu,L,A,K,Kabs
def qrho(ms,A,Kabs,rho):
    W=rho**np.abs(ms)
    Bm=Kabs/np.abs(A)[:,None]            # |K_mj|/|A_m|
    return np.max((W[:,None]*Bm).sum(0)/W)
def analyse(a0,dl,w,Om,eps,rho0=0.15,Mb=40):
    ms,nu,L,A,K,Kabs=Kmat(a0,dl,w,Om,eps,Mb); n=len(ms); i0=Mb
    q15=qrho(ms,A,Kabs,1.5); rg=rho0/eps; qg=qrho(ms,A,Kabs,rg) if rg>=1 else np.inf
    # exact solution
    f=np.zeros(n,complex); f[i0]=0.5
    c=np.linalg.solve(np.diag(A)+K,f)
    g0=0.5/A[i0]
    out=dict(q15=q15,qg=qg,rg=rg)
    # graded bound on remainder of the sideband ratios
    if qg<1:
        gam=1/(1-qg); cb=lambda j: gam*abs(g0)*(eps/rho0)**abs(j)
        for s,name in ((1,'up'),(-1,'lo')):
            r=i0+s; z=eps*L[i0]
            Kfirst=dl*(1j*nu[i0]**0 if False else 0)
            # exact first-order coefficient: K10^(1) = dl*(i nu)^a0 *(-i)^s * z/2
            ipw0=dl*(abs(nu[i0])**a0*np.exp(1j*np.pi*a0/2))
            K1=ipw0*(-1j)**s*z/2
            t1=abs(K[r,i0]-K1)/abs(A[r])
            S0=sum(abs(K[i0,j])*cb(ms[j]-0) for j in range(n) if j!=i0)/abs(A[i0])/abs(g0)
            c0lo=abs(g0)*(1-S0-gam*abs(K[i0,i0])/abs(A[i0]))
            rest=abs(K[r,r])*cb(s)+sum(abs(K[r,j])*cb(ms[j]) for j in range(n) if j not in (i0,r))
            bound=t1+rest/(abs(A[r])*c0lo)
            ratio=c[r]/c[i0]; first=-K1/A[r]
            out[name]=(abs(ratio-first)/abs(first), bound/abs(first))   # relative actual, relative bound
    return out
if __name__=="__main__":
    print("a0 d w Om eps | q(1.5) | rho0/eps q_g | rel.remainder (actual/eps^2) up lo | rigorous rel bound/eps^2 up lo")
    for (a0,dl) in ((0.6,0.2),(0.4,0.2),(0.2,0.2),(0.8,0.2),(0.5,1.0)):
      for Om in (0.43,):
        for w in (0.7,1.1,1.4):
          for eps in (0.02,0.04):
            o=analyse(a0,dl,w,Om,eps)
            s=f"{a0} {dl} {w} {Om} {eps} | {o['q15']:.3f} | {o['qg']:.3f}"
            if 'up' in o: s+=f" | {o['up'][0]/eps**2:.2f} {o['lo'][0]/eps**2:.2f} | {o['up'][1]/eps**2:.1f} {o['lo'][1]/eps**2:.1f}"
            print(s)

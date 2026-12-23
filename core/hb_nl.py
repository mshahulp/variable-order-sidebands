"""Nonlinear harmonic-balance (Hill-type) system for u''+delta D^alpha(t) u + 2u+3u^2+u^3=F cos(w t), alpha=a0+eps sin(Om t)."""
import numpy as np
from scipy.special import iv
from scipy.signal import fftconvolve
from scipy.optimize import root
import hill
def setup(w,Om,a0,d,eps,K=3,M=6):
    ks=np.arange(-K,K+1); ms=np.arange(-M,M+1)
    nu=ks[:,None]*w+ms[None,:]*Om
    iw=1j*nu
    with np.errstate(all='ignore'):
        pw=np.where(nu==0,0,np.power(iw,a0)); L=np.where(nu==0,0,np.log(np.where(nu==0,1,iw)))
    ls=np.arange(-2*M,2*M+1)
    # B[k,m_src,l]
    B=np.zeros((len(ks),len(ms),len(ls)),complex)
    for i,l in enumerate(ls):
        B[:,:,i]=pw*(-1j)**(l%4)*iv(abs(l),eps*L)  # I_{-l}=I_l ; (-i)^l handled via %4 for negatives
    return dict(ks=ks,ms=ms,nu=nu,B=B,ls=ls,K=K,M=M,w=w,Om=Om,a0=a0,d=d,eps=eps)
def residual_c(c,S,F):
    K,M=S['K'],S['M']; ks,ms=S['ks'],S['ms']; nu=S['nu']; d=S['d']; ls=S['ls']
    r=(2-nu**2)*c
    mem=np.zeros_like(c)
    for i,l in enumerate(ls):
        tmp=S['B'][:,:,i]*c   # source (k,m')
        # target m=m'+l
        for mi,m in enumerate(ms):
            mt=m+l
            if -M<=mt<=M:
                mem[:,mt+M]+=tmp[:,mi]
    r=r+d*mem
    def conv(a,b):
        full=fftconvolve(a,b)
        return full[K:K+2*K+1, M:M+2*M+1]
    c2=conv(c,c)
    c3=conv(c2,c)
    r=r+3*c2+c3
    r[K+1,M]-=F/2; r[K-1,M]-=F/2
    return r
def solve(w,Om,a0,d,eps,F,K=3,M=6):
    S=setup(w,Om,a0,d,eps,K,M)
    H=hill.hill(w,Om,a0,d,eps,F=F,N=M)
    c0=np.zeros((2*K+1,2*M+1),complex)
    for n,v in H.items():
        if abs(n)<=M: c0[K+1,M+n]=v; c0[K-1,M-n]=np.conj(v)
    z0=np.concatenate([c0.real.ravel(),c0.imag.ravel()])
    n=c0.size
    def f(z):
        c=(z[:n]+1j*z[n:]).reshape(c0.shape); r=residual_c(c,S,F).ravel()
        return np.concatenate([r.real,r.imag])
    sol=root(f,z0,method='hybr',tol=1e-14)
    c=(sol.x[:n]+1j*sol.x[n:]).reshape(c0.shape)
    return c,sol.success,np.max(np.abs(f(sol.x)))
if __name__=="__main__":
    # check: linear limit F->0 vs hill
    w,Om,a0,d,eps=1.0,0.43,0.6,0.2,0.04
    for F in [1e-6,0.005]:
        c,ok,res=solve(w,Om,a0,d,eps,F)
        K,M=3,6
        r_up=c[K+1,M+1]/c[K+1,M]; r_lo=c[K+1,M-1]/c[K+1,M]
        H=hill.hill(w,Om,a0,d,eps,F=F,N=8)
        print(F,ok,res,'nl',r_up,r_lo,'lin',H[1]/H[0],H[-1]/H[0])

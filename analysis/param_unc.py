"""EXPLORATORY (comment 12): sensitivity of the inversion to wrong F, stiffness, modulation phase. Noise-free linear Hill signals (B)."""
import sys, numpy as np
import os; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','core'))
import hill
Om,F,eps,a0,d=0.43,0.005,0.04,0.6,0.2
def Af(nu,a,dd,k): return k-nu**2+dd*(1j*nu)**a
def inv(c0,cu,cl,w,Fa,k,th=0.0):
    # time-origin phase of the modulation unknown: observed sidebands carry exp(+-i th)
    Aq=Fa/c0
    a=(2/np.pi)*np.arctan2(Aq.imag,Aq.real-k+w**2); dd=Aq.imag/(w**a*np.sin(np.pi*a/2))
    G=dd*(1j*w)**a*np.log(1j*w)
    ep=2*Af(w+Om,a,dd,k)*(cu/c0)/(1j*G); em=-2*Af(w-Om,a,dd,k)*(cl/c0)/(1j*G)
    return a,dd,ep,em
print("w | case | d alpha0 | rel d delta % | eps+ (Re,Im)/eps | eps- (Re,Im)/eps | eps+*eps-/eps^2")
for w in (0.7,0.9,1.1,1.4,1.6):
    H=hill.hill(w,Om,a0,d,eps,F=F,N=10); c0=2*H[0]; cu=2*H[1]; cl=2*H[-1]
    for name,Fa,k,th in (('exact',F,2,0),('F+1%',F*1.01,2,0),('k+1%',F,2.02,0),('k+5%',F,2.1,0),('phase+0.1rad',F,2,0.1)):
        # phase: observed r+ = r+ e^{i th}, r- = r- e^{-i th}
        cu_=cu*np.exp(1j*th); cl_=cl*np.exp(-1j*th)
        a,dd,ep,em=inv(c0,cu_,cl_,w,Fa,k)
        print(f"{w} | {name} | {a-a0:+.4f} | {(dd-d)/d*100:+.2f} | ({ep.real/eps:.4f},{ep.imag/eps:+.4f}) | ({em.real/eps:.4f},{em.imag/eps:+.4f}) | {(ep*em/eps**2).real:.4f}{(ep*em/eps**2).imag:+.4f}j")

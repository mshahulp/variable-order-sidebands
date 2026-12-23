"""Prop. 2 tail check (exploratory numerics, double precision, not interval arithmetic).
For the weighted-l1 Neumann condition q_rho = sup_j sum_m (W_m/W_j)|K_mj|/|A_m|, W_m = rho^|m|, we evaluate the column sums
S_j for ALL |j| <= JMAX (default 3000) instead of the |j| <= 40 of the first check. The matrix is banded in practice:
|K_mj| <= delta |nu_j|^a0 I_|m-j|(eps|L_j|) decays factorially in |m-j|, so for each column only |m-j| <= KB are summed (KB=60 here;
the neglected rest is bounded and reported). Reported: max over |j|<=40, max over 40<|j|<=JMAX, the argmax, the trend of S_j with |j|,
min_m |A_m| over |m| <= JMAX, and the asymptotic lower bound |A_m| >= nu_m^2 - 2 - delta |nu_m|^a0.
Usage: python prop2_tail.py [JMAX]"""
import numpy as np, sys, itertools
from scipy.special import ive, iv
JMAX=int(sys.argv[1]) if len(sys.argv)>1 else 3000
KB=60
def cols(a0,dl,w,Om,eps,rho,JMAX=JMAX):
    ms=np.arange(-JMAX-KB,JMAX+KB+1); nu=w+ms*Om
    ipow=np.abs(nu)**a0                    # |(i nu)^a0|
    L=np.log(np.abs(nu))+1j*np.pi/2*np.sign(nu)
    A=2-nu**2+dl*np.abs(nu)**a0*np.exp(1j*np.pi*a0/2*np.sign(nu))
    Aabs=np.abs(A); za=eps*np.abs(L)
    S=np.zeros(2*JMAX+1)
    kk=np.arange(-KB,KB+1)
    for n,j in enumerate(range(-JMAX,JMAX+1)):
        jj=j+JMAX+KB                      # index of column j in ms
        idx=jj+kk
        mm=ms[idx]
        Kabs=dl*ipow[jj]*np.where(kk==0, iv(0,za[jj])-1, iv(np.abs(kk),za[jj]))
        S[n]=np.sum(rho**(np.abs(mm)-abs(j))*Kabs/Aabs[idx])
    return ms,A,S
if __name__=="__main__":
    print(f"JMAX={JMAX}, KB={KB}")
    print("a0 w Om eps rho | max_{|j|<=40} | max_{40<|j|<=JMAX} (at j) | S_j at |j|=40,200,1000,JMAX | min|A_m| (|m|<=JMAX) | asympt. |A| bound at |m|=JMAX")
    worst=0
    for a0 in (0.2,0.4,0.6,0.8):
      for Om in (0.25,0.43,0.5):
        for w in (0.7,1.1,1.4,1.6):
          for eps,rho in ((0.04,1.5),(0.04,0.15/0.04)):
            dl=0.2
            ms,A,S=cols(a0,dl,w,Om,eps,rho)
            js=np.arange(-JMAX,JMAX+1)
            a40=S[np.abs(js)<=40].max(); m=np.abs(js)>40; atail=S[m].max(); jt=js[m][S[m].argmax()]
            smp=[S[np.abs(js)==x].max() for x in (40,200,1000,JMAX)]
            nu=w+ms*Om; mid=np.abs(ms)<=JMAX
            amin=np.abs(A[mid]).min(); asy=(nu[ms==JMAX]**2-2-dl*np.abs(nu[ms==JMAX])**a0)[0]
            worst=max(worst,atail)
            print(f"{a0} {w} {Om} {eps} {rho:.2f} | {a40:.4f} | {atail:.4f} ({jt}) | "+" ".join(f"{x:.2e}" for x in smp)+f" | {amin:.3f} | {asy:.1f}")
    print("worst tail column sum over all cases:",worst)

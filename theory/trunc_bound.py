import numpy as np
from rem_bound import *
def sup_rho(a0,dl,w,Om,eps,target=0.9,Mb=40):
    ms,nu,L,A,K,Kabs=Kmat(a0,dl,w,Om,eps,Mb)
    lo,hi=1.5,1e4
    for _ in range(60):
        mid=np.sqrt(lo*hi)
        if qrho(ms,A,Kabs,mid)<target: lo=mid
        else: hi=mid
    q15=qrho(ms,A,Kabs,1.5)
    return lo,q15,ms,A,Kabs
print("a0 d w eps | q(1.5) | rho' (q=0.9) | M=6 bound | M=10 bound  (relative to |c_0|~|g0|, weighted norm)")
for (a0,dl) in ((0.6,0.2),(0.4,0.2),(0.2,0.2),(0.8,0.2),(0.5,1.0)):
  for w in (0.7,1.1,1.4):
    eps=0.04
    rp,q15,ms,A,Kabs=sup_rho(a0,dl,w,0.43,eps)
    g=lambda M:(1.5/rp)**(M+1)*0.9/(1-0.9)/(1-q15)*(1/(1-0.9))
    # ||c||_rho' <= |g0|/(1-0.9) ; ||(I-P)Tc||_rho <= (rho/rho')^(M+1) q_rho' ||c||_rho' ; error <= that/(1-q15)
    b=lambda M:(1.5/rp)**(M+1)*0.9*(1/(1-0.9))/(1-q15)
    print(a0,dl,w,eps,f"| {q15:.3f} | {rp:.1f} | {b(6):.2e} | {b(10):.2e}")
# critical eps for q(1.5)<1, over sets and omegas, Om in 0.25,0.43,0.5
print("critical eps (q_1.5=1):")
for (a0,dl) in ((0.6,0.2),(0.4,0.2),(0.2,0.2),(0.8,0.2),(0.5,1.0)):
  worst=9
  for Om in (0.25,0.43,0.5):
    for w in (0.7,0.9,1.1,1.4,1.6):
      lo,hi=0.0,1.0
      for _ in range(25):
        mid=(lo+hi)/2; ms,nu,L,A,K,Kabs=Kmat(a0,dl,w,Om,mid,25)
        if qrho(ms,A,Kabs,1.5)<1: lo=mid
        else: hi=mid
      worst=min(worst,lo)
  print(a0,dl,f"{worst:.3f}")

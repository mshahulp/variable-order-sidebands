"""Inversion (Theorem 4) on the robustness data, blind: alpha0, delta from the carrier at each frequency, eps from the sidebands."""
import json, numpy as np
OM=0.43; EPS=0.04
def load(path):
    rows={}
    for l in open(path):
        if l.strip(): r=json.loads(l); rows[r['id']]=r
    return rows
R=load('data_R/results_main.jsonl'); R2=load('data_R2/results_main.jsonl')
HELD=[0.7,0.9,1.1,1.4,1.6]
def coefs(r,fit): return np.array([complex(a,b) for a,b in r[fit]['c']])
def extrap(S,order,hs):  # S: dict h-> value; extrap with pair (hs[1],hs[2])
    h1,h2=hs
    return 2*S[h2]-S[h1] if order==1 else (4*S[h2]-S[h1])/3
def estimate(rows,key,model,w,fit,order,hs,allh):
    # F extrapolation then h extrapolation, for carrier-per-F (q=c0/F) and for the sideband ratios
    def val(F,h,idx): 
        c=coefs(rows[f"{key}_{model}_w{w}_e0.04_F{F}_h{h}"],fit); return c[idx]
    out={}
    for name,f in [('q',lambda F,h: val(F,h,0)/F),('up',lambda F,h: val(F,h,2)/val(F,h,0)),('lo',lambda F,h: val(F,h,1)/val(F,h,0))]:
        rF={h:2*f(0.0025,h)-f(0.005,h) for h in allh}
        out[name]=extrap(rF,order,hs)
    return out
def invert(e,w,d_known=None):
    A=1/e['q']                    # A = F/c  (x-1 = Re(c e^{i w t}))
    a0=(2/np.pi)*np.arctan2(A.imag,A.real-2+w**2); d=A.imag/(w**a0*np.sin(np.pi*a0/2))
    L=np.log(1j*w); G=d*(1j*w)**a0*L
    Ap=lambda nu: 2-nu**2+d*(1j*nu)**a0
    eu=2*Ap(w+OM)*e['up']/(1j*G); el=-2*Ap(w-OM)*e['lo']/(1j*G)
    return a0,d,eu,el
cfg=[('S1',R,'fit200',2,(0.02,0.01),[0.04,0.02,0.01],0.4,0.2),('S3',R,'fit200',2,(0.02,0.01),[0.04,0.02,0.01],0.6,0.5),
     ('S2',R2,'fit300',2,(0.01,0.005),[0.04,0.02,0.01,0.005],0.8,0.2)]
for key,rows,fit,order,hs,allh,a0t,dt in cfg:
    print(f"\n=== {key}: true alpha0={a0t}, delta={dt}, eps={EPS} (extrapolation order {order}, {fit})")
    for model in ['B','C','CD']:
        print(f" model {model}: omega | alpha0_est delta_est | eps_est upper (re, im) | eps_est lower (re, im)")
        for w in HELD:
            a0,d,eu,el=invert(estimate(rows,key,model,w,fit,order,hs,allh),w)
            print(f"   {w:3.1f} | {a0:.4f} {d:.4f} | {eu.real:.5f} {eu.imag:+.5f} | {el.real:.5f} {el.imag:+.5f}")

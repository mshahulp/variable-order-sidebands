"""Inversion (Theorem 4) on first-campaign data (alpha0=0.6, delta=0.2) for eps = 0.02, 0.04, 0.08 (exploratory script; stored for the repository)."""
import os, json, numpy as np
OM=0.43
rows={json.loads(l)['id']:json.loads(l) for l in open(os.environ.get('VOSB_DATA','../data')+'/c1_results_main.jsonl') if l.strip()}
HELD=[0.7,0.9,1.1,1.4,1.6]
def coefs(r,fit): return np.array([complex(a,b) for a,b in r[fit]['c']])
def est(model,w,eps,fit='fit200',allh=(0.04,0.02,0.01)):
    def val(F,h,idx): return coefs(rows[f"{model}_w{w}_e{eps}_F{F}_h{h}"],fit)[idx]
    out={}
    for name,f in [('q',lambda F,h: val(F,h,0)/F),('up',lambda F,h: val(F,h,2)/val(F,h,0)),('lo',lambda F,h: val(F,h,1)/val(F,h,0))]:
        rF={h:2*f(0.0025,h)-f(0.005,h) for h in allh}
        out[name]=(4*rF[0.01]-rF[0.02])/3
    return out
def invert(e,w):
    A=1/e['q']; a0=(2/np.pi)*np.arctan2(A.imag,A.real-2+w**2); d=A.imag/(w**a0*np.sin(np.pi*a0/2))
    G=d*(1j*w)**a0*np.log(1j*w); Ap=lambda nu: 2-nu**2+d*(1j*nu)**a0
    return a0,d,2*Ap(w+OM)*e['up']/(1j*G),-2*Ap(w-OM)*e['lo']/(1j*G)
res={}
for eps in (0.02,0.04,0.08):
    for model in ('B','CD'):
        for w in HELD:
            a0,d,eu,el=invert(est(model,w,eps),w); res[(model,eps,w)]=(a0,d,eu,el)
    B=[res[('B',eps,w)] for w in HELD]
    print(f"eps={eps}: B alpha0 max err {max(abs(b[0]-0.6) for b in B):.4f} delta max err {max(abs(b[1]-0.2) for b in B):.4f} eps rel err max {100*max(max(abs(b[2].real-eps),abs(b[3].real-eps))/eps for b in B):.3f}% |Im| max {max(max(abs(b[2].imag),abs(b[3].imag)) for b in B):.1e}")
eps=0.04
ib=max(max(abs(res[('B',eps,w)][2].imag),abs(res[('B',eps,w)][3].imag)) for w in HELD)
print("CD |Im eps_est| / max B |Im| at eps=0.04:",{w:round(max(abs(res[('CD',eps,w)][2].imag),abs(res[('CD',eps,w)][3].imag))/ib,1) for w in HELD})
print("CD Im range:",min(res[('CD',eps,w)][2].imag for w in HELD),max(res[('CD',eps,w)][2].imag for w in HELD),"Re within %.2f%% of 0.04"%(100*max(abs(res[('CD',eps,w)][2].real-eps)/eps for w in HELD)))

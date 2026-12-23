"""Freeze for campaign R5. Run before any R5 run. Writes pkg/cR5/ctrl_params_R5.json and predictions_R5.json (Hill / harmonic-balance references)."""
import json, datetime, numpy as np, hb_nl, warnings; warnings.filterwarnings('ignore')
SETS={'S0':[0.6,0.2],'S4':[0.2,0.2]}
HELD=[0.7,0.9,1.1,1.4,1.6]
# group: set, Omega, eps, x0, v0, F list, T, models, omegas, h list
def orbit_start(w,Om,a0,d,e,F,K,M):
    """x0, v0 of the harmonic-balance periodic orbit at t = 0 (x = 1 + u)."""
    c,ok,res=hb_nl.solve(w,Om,a0,d,e,F,K=K,M=M)
    ks=np.arange(-K,K+1); ms=np.arange(-M,M+1); nu=ks[:,None]*w+ms[None,:]*Om
    u0=c.sum(); v0=(1j*nu*c).sum()
    assert abs(u0.imag)<1e-10 and abs(v0.imag)<1e-10, (u0,v0)
    return float(1+u0.real), float(v0.real)
X_T6o=orbit_start(1.4,0.43,0.6,0.2,0.04,0.05,5,10)
X_Z6o=orbit_start(1.4,0.43,0.6,0.2,0.0,0.05,7,2)
print('orbit starts: T6o',X_T6o,' Z6o',X_Z6o)
GROUPS={
 'Z6' :['S0',0.43,0.0,1.0,0.0,[0.05],6400.0,['B'],[1.4],[0.04,0.02]],
 'Z7a':['S0',0.43,0.0,1.2,0.0,[0.05],6400.0,['B'],[1.4],[0.02]],
 'Z6o':['S0',0.43,0.0,X_Z6o[0],X_Z6o[1],[0.05],6400.0,['B'],[1.4],[0.04,0.02]],
 'T6' :['S0',0.43,0.04,1.0,0.0,[0.05],6400.0,['B'],[1.4],[0.04,0.02]],
 'T6a':['S0',0.43,0.04,1.2,0.0,[0.05],6400.0,['B'],[1.4],[0.04,0.02]],
 'T6o':['S0',0.43,0.04,X_T6o[0],X_T6o[1],[0.05],6400.0,['B'],[1.4],[0.04,0.02]],
 'A6' :['S4',0.50,0.04,1.0,0.0,[0.005,0.0025],1600.0,['B'],HELD,[0.04,0.02,0.01]],
}
pred={}
for g,(k,Om,e,x0,v0,Fs,T,ms,ws,hs) in GROUPS.items():
    a0,d=SETS[k]
    for w in ws:
        for F in Fs:
            key=f"{g}_w{w}_F{F}"
            if e>0:
                K,M=5,10; c,ok,res=hb_nl.solve(w,Om,a0,d,e,F,K=K,M=M)
                up=c[K+1,M+1]/c[K+1,M]; lo=c[K+1,M-1]/c[K+1,M]
                pred[key]=dict(up=[float(up.real),float(up.imag)],lo=[float(lo.real),float(lo.imag)],res=float(res),K=K,M=M)
            else:
                K,M=7,2; c,ok,res=hb_nl.solve(w,Om,a0,d,0.0,F,K=K,M=M)
                H=[2*c[K+kh,M] for kh in (1,2,3)]
                pred[key]=dict(H=[[float(h.real),float(h.imag)] for h in H],res=float(res),K=K,M=M)
json.dump(dict(frozen_at_utc=datetime.datetime.utcnow().isoformat()+'Z',sets=SETS,groups=GROUPS,windows=[400,800,1600,3200]),
          open('pkg/cR5/ctrl_params_R5.json','w'),indent=1)
json.dump(pred,open('predictions_R5.json','w'),indent=1)
print(len(pred),'predictions; max residual',max(v['res'] for v in pred.values()))

import json, numpy as np, hashlib, datetime
import ctrl_gen, hb_nl
SETS={'S1':(0.4,0.2),'S2':(0.8,0.2),'S3':(0.6,0.5)}
OM=0.43
params={}
for k,(a0,d) in SETS.items():
    g=ctrl_gen.make(a0,d)
    params[k]={'C':list(map(float,g['calibrate']('C',[1.0]))),'CD':list(map(float,g['calibrate']('CD',[0.8,1.0,1.2])))}
    print(k,a0,d,params[k])
# frozen predictions for B (nonlinear Hill system, K=3,M=6): sideband ratios
pred={}
HELD=[0.7,0.9,1.1,1.4,1.6]
cases=[(k,a0,d,w,0.04,F) for k,(a0,d) in SETS.items() for w in HELD for F in (0.005,0.0025)]
cases+=[('S0',0.6,0.2,w,0.04,F) for w in HELD for F in (0.02,0.05)]
for k,a0,d,w,e,F in cases:
    c,ok,res=hb_nl.solve(w,OM,a0,d,e,F,K=3,M=6)
    pred[f"{k}_w{w}_e{e}_F{F}"]=dict(up=[float(c[4,7].real/c[4,6].real) if False else complex(c[4,7]/c[4,6]).real, complex(c[4,7]/c[4,6]).imag],
                                    lo=[complex(c[4,5]/c[4,6]).real, complex(c[4,5]/c[4,6]).imag],res=float(res))
json.dump(dict(frozen_at_utc=datetime.datetime.utcnow().isoformat()+'Z',sets=SETS,Omega=OM,params=params),open('campaign_pkg_R/ctrl_params_R.json','w'),indent=1)
json.dump(pred,open('predictions_R_B.json','w'),indent=1)
print(len(pred),'predictions; max residual',max(v['res'] for v in pred.values()))

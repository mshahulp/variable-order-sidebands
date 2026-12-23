"""Freeze for campaign R3: control parameters and nonlinear-Hill predictions of model B. Run before any R3 data exist."""
import json, datetime, numpy as np, ctrl_gen, hb_nl
SETS={'S0':(0.6,0.2),'S4':(0.2,0.2),'S5':(0.5,1.0)}
c1=json.load(open('/home/claude/vo_duffing/ctrl_params.json'))      # frozen first-campaign calibration for S0 (C: omega=1; CD: 0.8,1.0,1.2)
params={'S0':{'C':c1['C'],'CD':c1['CD']}}
for k in ['S4','S5']:
    a0,d=SETS[k]; g=ctrl_gen.make(a0,d)
    params[k]={'C':list(map(float,g['calibrate']('C',[1.0]))),'CD':list(map(float,g['calibrate']('CD',[0.8,1.0,1.2])))}
    print(k,params[k])
GROUPS={ # group: (set, Omega, eps, x0, v0, F list)
 'O25':('S0',0.25,0.04,1.0,0.0,[0.005,0.0025]),
 'O50':('S0',0.50,0.04,1.0,0.0,[0.005,0.0025]),
 'I1' :('S0',0.43,0.04,1.3,0.0,[0.005,0.0025]),
 'I2' :('S0',0.43,0.04,0.7,0.2,[0.005,0.0025]),
 'F01':('S0',0.43,0.04,1.0,0.0,[0.01]),
 'F02':('S0',0.43,0.04,1.0,0.0,[0.02]),
 'S4' :('S4',0.43,0.04,1.0,0.0,[0.005,0.0025]),
 'S5' :('S5',0.43,0.04,1.0,0.0,[0.005,0.0025]),
 'E12':('S0',0.43,0.12,1.0,0.0,[0.005,0.0025]),
}
HELD=[0.7,0.9,1.1,1.4,1.6]
pred={}
for g,(k,Om,e,x0,v0,Fs) in GROUPS.items():
    a0,d=SETS[k]; K,M=3,(8 if e>0.1 else 6)
    for w in HELD:
        for F in Fs:
            c,ok,res=hb_nl.solve(w,Om,a0,d,e,F,K=K,M=M)
            up=c[K+1,M+1]/c[K+1,M]; lo=c[K+1,M-1]/c[K+1,M]
            pred[f"{g}_w{w}_F{F}"]=dict(up=[float(up.real),float(up.imag)],lo=[float(lo.real),float(lo.imag)],res=float(res),K=K,M=M)
json.dump(dict(frozen_at_utc=datetime.datetime.utcnow().isoformat()+'Z',sets=SETS,groups=GROUPS,params=params),open('pkg/cR3/ctrl_params_R3.json','w'),indent=1)
json.dump(pred,open('predictions_R3_B.json','w'),indent=1)
print(len(pred),'predictions; max residual',max(v['res'] for v in pred.values()))

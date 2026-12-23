"""Freeze for campaign R4. Run before any R4 data exist. Control calibrations are the ones frozen on 13 Dec for R3 (unchanged)."""
import json, datetime, numpy as np, hb_nl
R3=json.load(open('/home/claude/v3/pkg/cR3/ctrl_params_R3.json'))
SETS={'S0':R3['sets']['S0'],'S4':R3['sets']['S4']}
params={k:R3['params'][k] for k in SETS}
HELD=[0.7,0.9,1.1,1.4,1.6]
# group: set, Omega, eps, x0, v0, F list, T, models, omegas, h list
GROUPS={
 'A4' :['S4',0.43,0.04,1.0,0.0,[0.005,0.0025],1600.0,['B','C','CD'],HELD,[0.04,0.02,0.01]],
 'T4' :['S0',0.43,0.04,1.0,0.0,[0.02,0.035,0.05],3200.0,['B'],[1.4],[0.04,0.02]],
 'T4b':['S0',0.43,0.04,1.0,0.0,[0.05],3200.0,['B'],[1.1],[0.04,0.02]],
  'Z5' :['S0',0.43,0.0,1.0,0.0,[0.05],1600.0,['B'],[1.4],[0.005]],
 'Z4' :['S0',0.43,0.0,1.0,0.0,[0.05],1600.0,['B'],[1.4,1.1],[0.04,0.02,0.01]],
}
pred={}
for g,(k,Om,e,x0,v0,Fs,T,ms,ws,hs) in GROUPS.items():
    a0,d=SETS[k]
    for w in ws:
        for F in Fs:
            if e>0:
                K,M=5,10; c,ok,res=hb_nl.solve(w,Om,a0,d,e,F,K=K,M=M)
                up=c[K+1,M+1]/c[K+1,M]; lo=c[K+1,M-1]/c[K+1,M]
                pred[f"{g}_w{w}_F{F}"]=dict(up=[float(up.real),float(up.imag)],lo=[float(lo.real),float(lo.imag)],res=float(res),K=K,M=M)
            else:
                K,M=7,2; c,ok,res=hb_nl.solve(w,Om,a0,d,0.0,F,K=K,M=M)
                H=[2*c[K+kh,M] for kh in (1,2,3)]
                pred[f"{g}_w{w}_F{F}"]=dict(H=[[float(h.real),float(h.imag)] for h in H],res=float(res),K=K,M=M)
json.dump(dict(frozen_at_utc=datetime.datetime.utcnow().isoformat()+'Z',sets=SETS,groups=GROUPS,params=params,
               windows=[200,400,800,1600]),open('pkg/cR4/ctrl_params_R4.json','w'),indent=1)
json.dump(pred,open('predictions_R4.json','w'),indent=1)
print(len(pred),'predictions; max residual',max(v['res'] for v in pred.values()))

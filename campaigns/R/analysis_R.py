"""Robustness campaign R: analysis, written before any main-run data exist; run once on the full file.
Ratios: up = c[2]/c[0] (omega+Omega), lo = c[1]/c[0]; fit window t>=200.
(1) Model B vs the frozen nonlinear Hill prediction (predictions_R_B.json): value E=(4 r(h=.01)-r(h=.02))/3 at each F;
    relative difference |E-pred|/|pred|; u_extrap=|E(.02,.01)-E(.04,.02)|. Sets S1-S3 at F=.005,.0025, set S0 at F=.02,.05 (eps=.04).
(2) Controls C and CD vs B (sets S1-S3): F-extrapolation r0(h)=2 r(.0025)-r(.005), then h-extrapolation as in analysis_v1.py;
    relative difference of the sideband ratio, signed amplitude error and phase error (deg); compare with first-order theory (ctrl_gen).
Resolved: difference > 2*max(u_extrap, u_h)."""
import json, sys, csv, numpy as np
import ctrl_gen
FR=json.load(open('campaign_pkg_R/ctrl_params_R.json')); SETS={'S0':(0.6,0.2),**{k:tuple(v) for k,v in FR['sets'].items()}}
PRED=json.load(open('predictions_R_B.json'))
rows={}
for l in open(sys.argv[1] if len(sys.argv)>1 else 'data_R/results_main.jsonl'):
    if l.strip(): r=json.loads(l); rows[r['id']]=r
HS=[0.04,0.02,0.01]; HELD=[0.7,0.9,1.1,1.4,1.6]; OM=0.43
def rat(r):
    c=np.array([complex(a,b) for a,b in r['fit200']['c']]); return dict(up=c[2]/c[0],lo=c[1]/c[0])
rid=lambda k,m,w,e,F,h: f"{k}_{m}_w{w}_e{e}_F{F}_h{h}"
def hex_(S): # S[h] -> E2, uncertainty
    E1=(4*S[0.02]-S[0.04])/3; E2=(4*S[0.01]-S[0.02])/3; return E2,abs(E2-E1)
out1=[]
for key,pr in PRED.items():
    k,w,e,F=key.split('_'); w=float(w[1:]); e=float(e[1:]); F=float(F[1:])
    for s in ['up','lo']:
        S={h:rat(rows[rid(k,'B',w,e,F,h)])[s] for h in HS}
        E,u=hex_(S); p=complex(*pr[s]); out1.append((k,w,F,s,abs(E-p)/abs(p)*100,u/abs(p)*100))
with open('results_R_B_vs_HB.csv','w',newline='') as f:
    wr=csv.writer(f); wr.writerow(['set','omega','F','sideband','rel_diff_pct','extrap_unc_pct']); wr.writerows(out1)
print('B vs frozen nonlinear Hill: max rel diff %',max(o[4] for o in out1),' median',np.median([o[4] for o in out1]))
for k in ['S1','S2','S3','S0']:
    sel=[o[4] for o in out1 if o[0]==k]; print(k,'max',max(sel),'median',np.median(sel))
out2=[]
for k in ['S1','S2','S3']:
    a0,d=SETS[k]; g=ctrl_gen.make(a0,d)
    for m in ['C','CD']:
        for w in HELD:
            for s in ['up','lo']:
                def d_(F,h): return rat(rows[rid(k,m,w,0.04,F,h)])[s]-rat(rows[rid(k,'B',w,0.04,F,h)])[s]
                rF={h:2*d_(0.0025,h)-d_(0.005,h) for h in HS}
                E,u=hex_(rF); u2=abs(rF[0.01]-rF[0.02])
                rB={h:2*rat(rows[rid(k,'B',w,0.04,0.0025,h)])[s]-rat(rows[rid(k,'B',w,0.04,0.005,h)])[s] for h in HS}
                B0,_=hex_(rB); rm=B0+E
                amp=(abs(rm)/abs(B0)-1)*100; ph=np.degrees(np.angle(rm/B0))
                U,Lo=g['sb'](m,w,np.array(FR['params'][k][m])); Ub,Lb=g['sbB'](w)
                th=(abs(((U-Ub) if s=='up' else (Lo-Lb))/ (Ub if s=='up' else Lb)))*100
                out2.append((k,m,w,s,abs(E)/abs(B0)*100,th,amp,ph,max(u,u2)/abs(B0)*100))
with open('results_R_controls.csv','w',newline='') as f:
    wr=csv.writer(f); wr.writerow(['set','model','omega','sideband','rel_diff_pct','theory_pct','amp_err_pct','phase_err_deg','unc_pct']); wr.writerows(out2)
for k in ['S1','S2','S3']:
    for m in ['C','CD']:
        sel=[o for o in out2 if o[0]==k and o[1]==m]
        print(k,m,'rel diff % range',round(min(o[4] for o in sel),2),round(max(o[4] for o in sel)),'max |sim-theory| pp',round(max(abs(o[4]-o[5]) for o in sel),2),
              'phase deg range',round(min(o[7] for o in sel),2),round(max(o[7] for o in sel),2))

"""Campaign R2 (alpha0 = 0.8), analysis written before any main-run data exist; run once on the full file.
Fit frequencies: w, w-Om, w+Om, w-2Om, w+2Om, 2w, Om, 2Om; windows t>=300 (primary) and t>=400 (stability); T = 600.
Extrapolation (stated in advance): first order in h, E1(h,h/2) = 2 r(h/2) - r(h); value = E1(0.01,0.005);
 u_h = |E1(0.01,0.005) - E1(0.02,0.01)|; observed order p = log2(|r(.02)-r(.01)|/|r(.01)-r(.005)|) must be in [0.7,1.3] for the first-order rule to be accepted,
 and in [1.7,2.3] the second-order rule E2 = (4 r(h/2)-r(h))/3 is used instead (cell-wise); outside both, the cell is reported unresolved.
(1) B vs frozen prediction (predictions_R2_B.json, Hill solution passed through the identical fit): relative difference, F = .005 and .0025.
(2) Controls: F-extrapolation r0 = 2 r(.0025) - r(.005) first, then h-extrapolation as above, on the difference to B; compare with first-order theory (ctrl_gen);
    amplitude and phase error of C+D; resolved = difference > 2*max(u_h,u_F) where u_F = |r0(.005..)| none; (F-extrapolation uncertainty not included).
"""
import json, sys, csv, numpy as np
import ctrl_gen
FR=json.load(open('campaign_pkg_R2/ctrl_params_R.json')); a0,d=FR['sets']['S2']; g=ctrl_gen.make(a0,d); P=FR['params']['S2']
PRED=json.load(open('predictions_R2_B.json'))['predictions']
rows={}
for l in open(sys.argv[1] if len(sys.argv)>1 else 'data_R2/results_main.jsonl'):
    if l.strip(): r=json.loads(l); rows[r['id']]=r
HELD=[0.7,0.9,1.1,1.4,1.6]; HS=[0.04,0.02,0.01,0.005]
def rat(r,fit):
    c=np.array([complex(a,b) for a,b in r[fit]['c']]); return dict(up=c[2]/c[0],lo=c[1]/c[0])
rid=lambda m,w,F,h: f"S2_{m}_w{w}_e0.04_F{F}_h{h}"
def extrap(S):
    p=np.log2(abs(S[0.02]-S[0.01])/abs(S[0.01]-S[0.005]))
    E1=lambda h:2*S[h/2]-S[h]; E2=lambda h:(4*S[h/2]-S[h])/3
    if 0.7<=p<=1.3: f=E1; rule=1
    elif 1.7<=p<=2.3: f=E2; rule=2
    else: return None,None,p,0
    return f(0.01),abs(f(0.01)-f(0.02)),p,rule
for fit in ['fit300','fit400']:
    out=[]
    for w in HELD:
        for F in [0.005,0.0025]:
            for s in ['up','lo']:
                S={h:rat(rows[rid('B',w,F,h)],fit)[s] for h in HS}
                v,u,p,rule=extrap(S); pr=PRED[f"S2_w{w}_e0.04_F{F}"][fit][s]; pr=complex(*pr)
                out.append((w,F,s,p,rule,None if v is None else abs(v-pr)/abs(pr)*100,None if u is None else u/abs(pr)*100))
    with open(f'results_R2_B_{fit}.csv','w',newline='') as f:
        wr=csv.writer(f); wr.writerow(['omega','F','side','order','rule','rel_diff_pct','unc_pct']); wr.writerows(out)
    ok=[o for o in out if o[5] is not None]
    print(fit,'B vs prediction: cells',len(out),'with accepted rule',len(ok),'max',max(o[5] for o in ok) if ok else None,'median',np.median([o[5] for o in ok]) if ok else None,
          'orders',np.round([o[3] for o in out],2).min(),np.round([o[3] for o in out],2).max())
    res=[]
    for m in ['C','CD']:
        for w in HELD:
            for s in ['up','lo']:
                def dif(F,h): return rat(rows[rid(m,w,F,h)],fit)[s]-rat(rows[rid('B',w,F,h)],fit)[s]
                rF={h:2*dif(0.0025,h)-dif(0.005,h) for h in HS}
                bF={h:2*rat(rows[rid('B',w,0.0025,h)],fit)[s]-rat(rows[rid('B',w,0.005,h)],fit)[s] for h in HS}
                v,u,p,rule=extrap(bF)
                if v is None: res.append((m,w,s,p,None)); continue
                f=(lambda S,h:2*S[h/2]-S[h]) if rule==1 else (lambda S,h:(4*S[h/2]-S[h])/3)
                dv=f(rF,0.01); du=abs(dv-f(rF,0.02)); B0=v; Mv=B0+dv
                U,Lo=g['sb'](m,w,np.array(P[m])); Ub,Lb=g['sbB'](w)
                th=abs(((U-Ub) if s=='up' else (Lo-Lb))/(Ub if s=='up' else Lb))*100
                res.append((m,w,s,p,abs(dv)/abs(B0)*100,th,(abs(Mv)/abs(B0)-1)*100,np.degrees(np.angle(Mv/B0)),du/abs(B0)*100))
    with open(f'results_R2_controls_{fit}.csv','w',newline='') as f:
        wr=csv.writer(f); wr.writerow(['model','omega','side','order','rel_diff_pct','theory_pct','amp_err_pct','phase_err_deg','unc_pct']); wr.writerows(res)
    for m in ['C','CD']:
        sel=[r for r in res if r[0]==m and r[4] is not None]
        print(fit,m,'cells',len(sel),'rel diff % range',round(min(r[4] for r in sel),2),round(max(r[4] for r in sel),2),'max |sim-theory| pp',round(max(abs(r[4]-r[5]) for r in sel),2))
    sel=[r for r in res if r[0]=='CD' and r[2]=='up' and r[4] is not None]
    print(fit,'CD upper: phase error (rad x 100) > amplitude error in',sum(abs(np.radians(r[7]))*100>abs(r[6]) for r in sel),'of',len(sel),'frequencies')

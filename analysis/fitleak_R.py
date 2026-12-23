"""Exploratory (post hoc): apply the campaign's fit (frequencies w, w-Om, w+Om, w-2Om, w+2Om, 2w; window 200-400) to the time series
synthesised from the frozen nonlinear Hill solution, to see how much of the B-vs-HB difference is fit leakage of unfitted components."""
import json, numpy as np, hb_nl, vocaputo as vc, csv
OM=0.43; K,M=3,6
SETS={'S0':(0.6,0.2),'S1':(0.4,0.2),'S2':(0.8,0.2),'S3':(0.6,0.5)}
rows=list(csv.DictReader(open('results_R_B_vs_HB.csv')))
# need Hill-direct vs sim difference too: rebuild from results
sim={}
for l in open('data_R/results_main.jsonl'):
    r=json.loads(l)
    if r['model']=='B': sim[r['id']]=r
def rat(r):
    c=np.array([complex(a,b) for a,b in r['fit200']['c']]); return dict(up=c[2]/c[0],lo=c[1]/c[0])
out=[]
t=np.arange(0,400.0+1e-9,0.01)
for k,w,F,s in [(r['set'],float(r['omega']),float(r['F']),r['sideband']) for r in rows]:
    a0,d=SETS[k]
    c,ok,res=hb_nl.solve(w,OM,a0,d,0.04,F,K=K,M=M)
    ks=np.arange(-K,K+1); ms=np.arange(-M,M+1)
    nu=ks[:,None]*w+ms[None,:]*OM
    x=np.real(sum(c[i,j]*np.exp(1j*nu[i,j]*t) for i in range(c.shape[0]) for j in range(c.shape[1])))  # includes DC at (0,0)
    x=x+1.0
    freqs=[w,w-OM,w+OM,w-2*OM,w+2*OM,2*w]
    icpt,cf=vc.fit_harmonics(t,x,freqs,200.0)
    fit={'up':cf[2]/cf[0],'lo':cf[1]/cf[0]}
    true={'up':c[K+1,M+1]/c[K+1,M],'lo':c[K+1,M-1]/c[K+1,M]}
    hs=[0.04,0.02,0.01]
    S={h:rat(sim[f"{k}_B_w{w}_e0.04_F{F}_h{h}"])[s] for h in hs}
    E=(4*S[0.01]-S[0.02])/3
    out.append((k,w,F,s,abs(fit[s]-true[s])/abs(true[s])*100,abs(E-true[s])/abs(true[s])*100,abs(E-fit[s])/abs(fit[s])*100))
print('set omega F side | leakage(HB fit vs HB true)% | sim vs HB true % | sim vs HB-through-fit %')
for o in out:
    if o[0] in ('S0','S2') or o[4]>0.1: print(o[0],o[1],o[2],o[3],*[round(x,3) for x in o[4:]])
S0=[o for o in out if o[0]=='S0']
print('S0 max sim-vs-true',max(o[5] for o in S0),' max sim-vs-HBfit',max(o[6] for o in S0))
oth=[o for o in out if o[0]!='S0' and o[0]!='S2']
print('S1,S3 max sim-vs-true',max(o[5] for o in oth),' max sim-vs-HBfit',max(o[6] for o in oth))

import json, numpy as np, hb_nl, vocaputo as vc, datetime
OM=0.43; K,M=3,6; a0,d=0.8,0.2
t=np.arange(0,600.0+1e-9,0.01)
pred={}
for w in [0.7,0.9,1.1,1.4,1.6]:
    for F in [0.005,0.0025]:
        c,ok,res=hb_nl.solve(w,OM,a0,d,0.04,F,K=K,M=M)
        ks=np.arange(-K,K+1); ms=np.arange(-M,M+1); nu=ks[:,None]*w+ms[None,:]*OM
        x=1+np.real(sum(c[i,j]*np.exp(1j*nu[i,j]*t) for i in range(c.shape[0]) for j in range(c.shape[1])))
        freqs=[w,w-OM,w+OM,w-2*OM,w+2*OM,2*w,OM,2*OM]
        e={}
        for ts in (300.0,400.0):
            icpt,cf=vc.fit_harmonics(t,x,freqs,ts)
            e[f"fit{int(ts)}"]={'up':[cf[2].real/cf[0].real*0+complex(cf[2]/cf[0]).real,complex(cf[2]/cf[0]).imag],'lo':[complex(cf[1]/cf[0]).real,complex(cf[1]/cf[0]).imag]}
        e['hill_true']={'up':[complex(c[4,7]/c[4,6]).real,complex(c[4,7]/c[4,6]).imag],'lo':[complex(c[4,5]/c[4,6]).real,complex(c[4,5]/c[4,6]).imag]}
        pred[f"S2_w{w}_e0.04_F{F}"]=e
json.dump(dict(frozen_at_utc=datetime.datetime.now(datetime.UTC).isoformat(),predictions=pred),open('predictions_R2_B.json','w'),indent=1)
print(len(pred))

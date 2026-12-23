"""Campaign R5 analysis, written before any main-run data exist; run once on the complete file.
Usage: python analysis_R5.py RESULTS.jsonl [PKGDIR]     (predictions_R5.json must be in the working directory or R5_PRED)
Conventions as in R4: ratios up = c[w+Om]/c[w], lo = c[w-Om]/c[w]; 'lat' = lattice fit (fitL), 'plain' = 6-frequency fit (fit); TS = window start.
h-extrapolation with h = .04,.02,.01: E=(4 r(.01)-r(.02))/3, uncertainty |E-(4 r(.02)-r(.04))/3|; with h = .04,.02: E=(4 r(.02)-r(.04))/3, shift |E-r(.02)|.
F-extrapolation (A6): r0 = 2 r(.0025) - r(.005).  Carrier error = |c_fit,k=1 - H1|/|H1| (fitH, harmonic fit), H1 = 2 c_1 of the harmonic-balance solution (K=7).
Criteria are those of the pre-registration document (Project: claude/R5_prereg_16dec.md)."""
import json, sys, csv, os, numpy as np
RES=sys.argv[1]; PKG=sys.argv[2] if len(sys.argv)>2 else 'pkg/cR5'
OUT=os.environ.get('R5_OUT','.')
FR=json.load(open(os.path.join(PKG,'ctrl_params_R5.json')))
SETS={k:tuple(v) for k,v in FR['sets'].items()}; GROUPS=FR['groups']
PRED=json.load(open(os.environ.get('R5_PRED','predictions_R5.json')))
rows={}
for l in open(RES):
    if l.strip(): r=json.loads(l); rows[r['id']]=r
rid=lambda g,m,w,F,h: f"{g}_{m}_w{w}_F{F}_h{h}_T{int(GROUPS[g][6])}"
def coefs(r,fit): return np.array([complex(a,b) for a,b in r[fit]['c']])
def ratios(r,ts,kind,Om,w):
    if kind=='plain':
        c=coefs(r,f'fit{ts}'); return dict(up=c[2]/c[0],lo=c[1]/c[0],c0=c[0])
    f=r[f'fitL{ts}']; fr=[round(x,12) for x in f['freqs']]; c=coefs(r,f'fitL{ts}')
    def get(x): v=c[fr.index(round(abs(x),12))]; return v if x>=0 else np.conj(v)
    return dict(up=get(w+Om)/get(w),lo=get(w-Om)/get(w),c0=get(w))
def has(g,m,w,F,h,ts):
    k=rid(g,m,w,F,h); return k in rows and f'fit{ts}' in rows[k]
def hex3(S): E1=(4*S[0.02]-S[0.04])/3; E2=(4*S[0.01]-S[0.02])/3; return E2,abs(E2-E1)
def hex2(S): E=(4*S[0.02]-S[0.04])/3; return E,abs(E-S[0.02])
def order(S): return np.log2(abs(S[0.04]-S[0.02])/abs(S[0.02]-S[0.01]))
C={}
exp=sum(len(Fs)*len(ms)*len(ws)*len(hs) for (k,Om,e,x0,v0,Fs,T,ms,ws,hs) in GROUPS.values())
missing=[g for g,(k,Om,e,x0,v0,Fs,T,ms,ws,hs) in GROUPS.items() for h in hs for F in Fs for w in ws for m in ms if rid(g,m,w,F,h) not in rows]
print(f'completeness: {len(rows)} runs present, {exp} expected, missing {len(missing)}; all finite: {all(r["finite"] for r in rows.values())}')
C['R5-C0 complete and finite']=(len(missing)==0) and all(r['finite'] for r in rows.values())
# ===== A6: alpha0=0.2, Omega=0.5, model B =====
k,Om,e,x0,v0,Fs,T,ms,ws,hs=GROUPS['A6']; a0,d=SETS[k]; HS=[0.04,0.02,0.01]
ok_w=[w for w in ws if all(has('A6','B',w,F,h,400) for F in Fs for h in HS)]
out_a=[]
for ts in (400,800):
    for F in Fs:
        for w in ok_w:
            if not all(has('A6','B',w,F,h,ts) for h in HS): continue
            pr=PRED[f'A6_w{w}_F{F}']
            for s in ('up','lo'):
                S={h:ratios(rows[rid('A6','B',w,F,h)],ts,'lat',Om,w)[s] for h in HS}
                E,u=hex3(S); p=complex(*pr[s]); out_a.append([ts,F,w,s,abs(E-p)/abs(p)*100,u/abs(p)*100,E])
with open(os.path.join(OUT,'R5_A6_B_vs_Hill.csv'),'w',newline='') as f:
    wr=csv.writer(f); wr.writerow(['window_start','F','omega','side','pct_vs_hill','h_unc_pct']); wr.writerows([o[:6] for o in out_a])
print('\n(A6-a) B vs frozen Hill (alpha0=0.2, Omega=0.5), lattice fit, h-extrapolated, percent')
for ts in (400,800):
    sel=[o for o in out_a if o[0]==ts]
    if sel: print(f'  start {ts}: max {max(o[4] for o in sel):.4f} median {np.median([o[4] for o in sel]):.4f}; max h-uncertainty {max(o[5] for o in sel):.4f}')
C['A6-1 B vs Hill (lattice, h-extrap) <= 0.2% for starts 400 and 800, all omega']=bool(out_a) and len(out_a)==40 and max(o[4] for o in out_a)<=0.2
st=[]
for F in Fs:
    for w in ok_w:
        for s in ('up','lo'):
            a=[o for o in out_a if o[0]==400 and o[1]==F and o[2]==w and o[3]==s]; b=[o for o in out_a if o[0]==800 and o[1]==F and o[2]==w and o[3]==s]
            if a and b: st.append(abs(a[0][6]-b[0][6])/abs(b[0][6])*100)
print(f'  window 400 vs 800: max difference {max(st) if st else float("nan"):.4f} %')
C['A6-2 window 400 vs 800 within 0.2%']=bool(st) and max(st)<=0.2
def invert(q,up,lo,w,Om_):
    Aq=1/q
    a0_=(2/np.pi)*np.arctan2(Aq.imag,Aq.real-2+w**2); d_=Aq.imag/(w**a0_*np.sin(np.pi*a0_/2))
    G=d_*(1j*w)**a0_*np.log(1j*w); Ap=lambda nu: 2-nu**2+d_*(1j*nu)**a0_
    return a0_,d_,2*Ap(w+Om_)*up/(1j*G),-2*Ap(w-Om_)*lo/(1j*G)
out_f=[]
for w in ok_w:
    ex=lambda fn: hex3({h:2*fn(0.0025,h)-fn(0.005,h) for h in HS})[0]
    q=ex(lambda F,h: ratios(rows[rid('A6','B',w,F,h)],400,'plain',Om,w)['c0']/F)
    up=ex(lambda F,h: ratios(rows[rid('A6','B',w,F,h)],400,'plain',Om,w)['up']); lo=ex(lambda F,h: ratios(rows[rid('A6','B',w,F,h)],400,'plain',Om,w)['lo'])
    a0e,de,eu,el=invert(q,up,lo,w,Om); out_f.append([w,a0e-a0,(de-d)/d*100,eu.real,eu.imag,el.real,el.imag,(eu.real-e)/e*100])
with open(os.path.join(OUT,'R5_A6_inversion.csv'),'w',newline='') as f:
    wr=csv.writer(f); wr.writerow(['omega','alpha0_err','delta_rel_err_pct','re_eps_up','im_eps_up','re_eps_lo','im_eps_lo','eps_rel_err_up_pct']); wr.writerows(out_f)
if out_f: print(f'\n(A6-c) inversion of B: max |alpha0 err| {max(abs(o[1]) for o in out_f):.4f}, max |delta err| {max(abs(o[2]) for o in out_f):.3f} %, max |eps err| {max(abs(o[7]) for o in out_f):.3f} %, max |Im eps_up| {max(abs(o[4]) for o in out_f):.2e}')
C['A6-3 inversion (B): alpha0 <= .003, delta <= .5 %, eps <= 1 %']=len(out_f)==5 and all(abs(o[1])<=0.003 and abs(o[2])<=0.5 and abs(o[7])<=1.0 for o in out_f)
ords=[order({h:ratios(rows[rid('A6','B',w,F,h)],400,'plain',Om,w)[s] for h in HS}) for F in Fs for w in ok_w for s in ('up','lo') if all(has('A6','B',w,F,h,400) for h in HS)]
if ords:
    fo=np.mean([1.7<=x<=2.3 for x in ords]); print(f'(A6-d) observed h-order (window 400): {min(ords):.2f}-{max(ords):.2f}; fraction in [1.7,2.3] = {fo:.3f}')
    C['A6-4 observed h-order in [1.7,2.3] for >= 95% of cells']=fo>=0.95
# ===== T6: long windows and initial data at w=1.4, F=0.05, eps=0.04 =====
def tail(g,w=1.4,F=0.05,hs=(0.04,0.02)):
    Om=GROUPS[g][1]; pr=PRED[f'{g}_w{w}_F{F}']; res_={}; Es={}
    for ts in (400,800,1600,3200):
        if not all(has(g,'B',w,F,h,ts) for h in hs): continue
        for s in ('up','lo'):
            S={h:ratios(rows[rid(g,'B',w,F,h)],ts,'lat',Om,w)[s] for h in hs}
            E,sh=hex2(S); p=complex(*pr[s]); res_[(ts,s)]=(abs(E-p)/abs(p)*100,sh/abs(p)*100); Es[(ts,s)]=E
    return res_,Es
T={g:tail(g) for g in ('T6','T6a','T6o')}
with open(os.path.join(OUT,'R5_T6_tail.csv'),'w',newline='') as f:
    wr=csv.writer(f); wr.writerow(['group','x0','v0','window_start','side','pct_vs_hill','h_shift_pct'])
    for g in T:
        for (ts,s),v in sorted(T[g][0].items()): wr.writerow([g,GROUPS[g][3],GROUPS[g][4],ts,s,f'{v[0]:.5f}',f'{v[1]:.5f}'])
print('\n(T6) B vs Hill at w=1.4, F=0.05, eps=0.04 (lattice, h-extrapolated from .04/.02), %; columns window start 400/800/1600/3200 (up | lo)')
for g,lab in (('T6','equilibrium start x0=1'),('T6a','displaced start x0=1.2'),('T6o','orbit start (HB orbit at t=0)')):
    print(f'  {g} ({lab}): '+'  '.join(f"{ts}: {T[g][0].get((ts,'up'),(np.nan,))[0]:.3f}|{T[g][0].get((ts,'lo'),(np.nan,))[0]:.3f}" for ts in (400,800,1600,3200)))
t6=T['T6'][0]; t6o=T['T6o'][0]
d3200=[t6.get((3200,s),(np.nan,))[0] for s in ('up','lo')]
if not np.isnan(d3200).any():
    print(f'  x0=1, start 3200: up {d3200[0]:.3f} lo {d3200[1]:.3f}')
    C['T6-1 x0=1: both sidebands <= 0.25% at start 3200 (slow tail supported)']=max(d3200)<=0.25
    C['T6-2 x0=1: max sideband discrepancy >= 0.40% at start 3200 [PASS = persists]']=max(d3200)>=0.40
C['T6-3 x0=1: monotone decay 400>800>1600>3200 (both sides)']=all(t6.get((a,s),(np.nan,))[0]>t6.get((b,s),(np.nan,))[0] for s in ('up','lo') for a,b in ((400,800),(800,1600),(1600,3200)))
o800=[t6o.get((800,s),(np.nan,))[0] for s in ('up','lo')]; o1600=[t6o.get((1600,s),(np.nan,))[0] for s in ('up','lo')]
if not np.isnan(o800).any():
    print(f'  orbit start: start 800 up {o800[0]:.3f} lo {o800[1]:.3f}; start 1600 up {o1600[0]:.3f} lo {o1600[1]:.3f}')
    C['O1 orbit start: both sidebands <= 0.10% at start 800 (initial transient explains the residual)']=max(o800)<=0.10
    C['O2 orbit start: max sideband discrepancy >= 0.30% at start 1600 [PASS = persists even from the orbit]']=max(o1600)>=0.30
# ===== Z6: eps=0 carrier =====
def carr(g,h,ts):
    Hn=complex(*PRED[f'{g}_w1.4_F0.05']['H'][0])
    if not has(g,'B',1.4,0.05,h,ts): return np.nan
    return abs(coefs(rows[rid(g,'B',1.4,0.05,h)],f'fitH{ts}')[0]-Hn)/abs(Hn)
print('\n(Z6) eps=0, w=1.4, F=0.05: relative carrier error to harmonic balance')
for g,h in (('Z6',0.04),('Z6',0.02),('Z7a',0.02),('Z6o',0.04),('Z6o',0.02)):
    print(f'  {g} (x0={GROUPS[g][3]:.4f}) h={h}: '+'  '.join(f'{ts}: {carr(g,h,ts):.2e}' for ts in (400,800,1600,3200)))
zo=[carr('Z6o',0.02,ts) for ts in (800,1600)]
if not np.isnan(zo).any():
    C['O3 eps=0 orbit start: carrier error <= 1e-4 at start 800 (h=0.02) (floor is an initial transient)']=zo[0]<=1e-4
    C['O4 eps=0 orbit start: carrier error >= 3e-4 at start 1600 (h=0.02) [PASS = floor persists]']=zo[1]>=3e-4
z=[carr('Z6',0.02,ts) for ts in (400,800,1600,3200)]
if not np.isnan(z).any():
    C['Z6-1 x0=1: carrier error decreases with window start (400>800>1600>3200)']=all(z[i]>z[i+1] for i in range(3))
print('\nCRITERIA')
for kk,v in C.items(): print(('PASS ' if v else 'FAIL ')+kk)

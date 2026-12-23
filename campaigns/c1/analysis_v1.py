"""Held-out comparison, protocol v0.3 (run once on the full results_main.jsonl).

Rules fixed before running:
  sideband ratios      up = c[2]/c[0] (omega+Omega), lo = c[1]/c[0] (omega-Omega); fit window t>=200
  F extrapolation      linear in F (quadratic nonlinearity of the double well gives a correction ~F):
                       r0(h) = 2 r(F=0.0025) - r(F=0.005)
  h extrapolation      second order: E(h1,h2) = (4 r(h2) - r(h1))/3 with h2 = h1/2
                       value = E(0.02, 0.01); u_extrap = |E(0.02,0.01) - E(0.04,0.02)|; u_h = |r0(0.01) - r0(0.02)|
  difference to B      extrapolation is linear, so extrapolate d = r_model - r_B at identical (h, F)
                       relative difference = |d| / |r_B extrapolated|
  resolved             |d| > 2 * max(u_extrap, u_h) computed on the difference series
"""
import sys, os, json, csv
import numpy as np
import hill, ctrl_pipeline as cp

OM, A0, DEL = 0.43, 0.6, 0.2
FR = json.load(open('FREEZE.json'))
P = {k: np.array(v) for k, v in FR['params'].items()}
HELD = [0.7, 0.9, 1.1, 1.4, 1.6]
EPS = [0.02, 0.04, 0.08]
HS = [0.04, 0.02, 0.01]
FS = [0.005, 0.0025]

rows = {}
for l in open(os.environ.get('VOSB_DATA','../../data')+'/c1_results_main.jsonl'):
    if l.strip():
        r = json.loads(l); rows[r['id']] = r


def coef(r, fit='fit200'):
    c = np.array([complex(a, b) for a, b in r[fit]['c']])
    return c


def ratios(r, fit='fit200'):
    c = coef(r, fit)
    return dict(up=c[2] / c[0], lo=c[1] / c[0], lo2=c[3] / c[0], up2=c[4] / c[0])


def rid(m, w, e, F, h):
    return f"{m}_w{w}_e{e}_F{F}_h{h}"


def series(m, w, e, key, fit='fit200'):
    return {(h, F): ratios(rows[rid(m, w, e, F, h)], fit)[key] for h in HS for F in FS}


def extrap(S):
    rF = {h: 2 * S[(h, 0.0025)] - S[(h, 0.005)] for h in HS}
    E1 = (4 * rF[0.02] - rF[0.04]) / 3
    E2 = (4 * rF[0.01] - rF[0.02]) / 3
    return E2, abs(E2 - E1), abs(rF[0.01] - rF[0.02]), rF


def diffseries(m, w, e, key, fit='fit200'):
    Sm, Sb = series(m, w, e, key, fit), series('B', w, e, key, fit)
    return {k: Sm[k] - Sb[k] for k in Sm}


def theory_rel(m, w):
    kind = 'CD' if m == 'CDdense' else m
    Ub, Lb = cp.sb_B(w); U, Lo = cp.sb(kind, w, P[m])
    return abs(U - Ub) / abs(Ub), abs(Lo - Lb) / abs(Lb)


out = []
print("=" * 110)
print("1. PRIMARY: relative difference of first-order sidebands to model B, extrapolated (h->0, F->0)")
print("   columns: pct = |r_model - r_B| / |r_B| in percent; +- = max(u_extrap,u_h) in percent; R = resolved; th = first-order theory")
print("=" * 110)
for e in EPS:
    print(f"\n--- eps = {e} ---")
    print(f"{'w':>4} {'model':>8} | {'upper %':>9} {'+-':>7} {'R':>2} {'th %':>6} | {'lower %':>9} {'+-':>7} {'R':>2} {'th %':>6} | {'|r_B up| %carrier':>17}")
    for w in HELD:
        Bup = extrap(series('B', w, e, 'up'))[0]; Blo = extrap(series('B', w, e, 'lo'))[0]
        for m in ['C', 'CD', 'CDdense']:
            res = {}
            for key, Bv in (('up', Bup), ('lo', Blo)):
                val, ue, uh, _ = extrap(diffseries(m, w, e, key))
                u = max(ue, uh)
                res[key] = (abs(val) / abs(Bv) * 100, u / abs(Bv) * 100, abs(val) > 2 * u)
            th = theory_rel(m, w)
            print(f"{w:4.1f} {m:>8} | {res['up'][0]:9.3f} {res['up'][1]:7.3f} {'Y' if res['up'][2] else 'n':>2} {th[0]*100:6.2f} | "
                  f"{res['lo'][0]:9.3f} {res['lo'][1]:7.3f} {'Y' if res['lo'][2] else 'n':>2} {th[1]*100:6.2f} | {abs(Bup)*100:17.4f}")
            out.append(dict(eps=e, w=w, model=m, up_pct=res['up'][0], up_u=res['up'][1], up_res=res['up'][2],
                            lo_pct=res['lo'][0], lo_u=res['lo'][1], lo_res=res['lo'][2], th_up=th[0] * 100, th_lo=th[1] * 100))
with open('results_primary.csv', 'w', newline='') as f:
    wr = csv.DictWriter(f, fieldnames=list(out[0].keys())); wr.writeheader(); wr.writerows(out)

print("\n" + "=" * 110)
print("2. VALIDATION of B against the Hill system (T2), first and second order, extrapolated values")
print("=" * 110)
print(f"{'eps':>5} {'w':>4} | {'up rel.err':>10} {'lo rel.err':>10} {'up2 rel.err':>11} {'lo2 rel.err':>11}")
for e in EPS:
    for w in HELD:
        H = hill.hill(w, OM, A0, DEL, e, N=12)
        row = []
        for key, n in (('up', 1), ('lo', -1), ('up2', 2), ('lo2', -2)):
            v = extrap(series('B', w, e, key))[0]
            th = H[n] / H[0]
            row.append(abs(v - th) / abs(th))
        print(f"{e:5.2f} {w:4.1f} | {row[0]:10.2e} {row[1]:10.2e} {row[2]:11.2e} {row[3]:11.2e}")

print("\n" + "=" * 110)
print("3. eps scaling of B (first order): |r(0.08)/4 r(0.02) - 1| and |r(0.04)/2 r(0.02) - 1|, upper / lower")
print("=" * 110)
for w in HELD:
    v = {e: (extrap(series('B', w, e, 'up'))[0], extrap(series('B', w, e, 'lo'))[0]) for e in EPS}
    print(f"w={w:3.1f} up: {abs(v[0.08][0]/(4*v[0.02][0])-1):.3e} {abs(v[0.04][0]/(2*v[0.02][0])-1):.3e} | lo: {abs(v[0.08][1]/(4*v[0.02][1])-1):.3e} {abs(v[0.04][1]/(2*v[0.02][1])-1):.3e}")

print("\n" + "=" * 110)
print("4. Window stability: change of the extrapolated relative differences (pct) when the fit starts at 300 instead of 200")
print("=" * 110)
mx = 0
for e in EPS:
    for w in HELD:
        for m in ['C', 'CD', 'CDdense']:
            for key in ('up', 'lo'):
                B2 = extrap(series('B', w, e, key, 'fit300'))[0]; B1 = extrap(series('B', w, e, key, 'fit200'))[0]
                a = abs(extrap(diffseries(m, w, e, key, 'fit300'))[0]) / abs(B2) * 100
                b = abs(extrap(diffseries(m, w, e, key, 'fit200'))[0]) / abs(B1) * 100
                mx = max(mx, abs(a - b))
print(f"max |pct(300) - pct(200)| over all cells = {mx:.4f} percentage points")

print("\n" + "=" * 110)
print("5. Diagnostics")
print("=" * 110)
print("Baseline A (eps=0) sideband ratio floor, h=0.02, F=0.005:")
for w in HELD:
    r = ratios(rows[rid('A', w, 0.0, 0.005, 0.02)])
    print(f"  w={w}: |up|={abs(r['up']):.1e} |lo|={abs(r['lo']):.1e}")
print("Observed h-order p for B upper sideband (F=0.005, eps=0.04): log2(|r.04-r.02| / |r.02-r.01|)")
for w in HELD:
    S = series('B', w, 0.04, 'up'); a = abs(S[(0.04, 0.005)] - S[(0.02, 0.005)]); b = abs(S[(0.02, 0.005)] - S[(0.01, 0.005)])
    print(f"  w={w}: p = {np.log2(a / b):.2f}")
print("Max late-time deviation from equilibrium xmax_late (max over models, eps, F, h):")
for w in HELD:
    xm = max(r['xmax_late'] for r in rows.values() if r['w'] == w)
    print(f"  w={w}: {xm:.4f}" + ("   <-- exceeds 0.05, report separately" if xm > 0.05 else ""))
print("F-correction at finest h, B upper, eps=0.04: |r0(F->0) - r(F=0.0025)| / |r0|")
for w in HELD:
    S = series('B', w, 0.04, 'up'); r0 = 2 * S[(0.01, 0.0025)] - S[(0.01, 0.005)]
    print(f"  w={w}: {abs(r0 - S[(0.01, 0.0025)]) / abs(r0):.2e}")

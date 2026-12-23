"""Campaign R3 analysis, written before any main-run data exist; run once on the complete file.
Usage: python analysis_R3.py RESULTS.jsonl [PKGDIR] [C1_RESULTS.jsonl]
Ratios: up = c[w+Om]/c[w], lo = c[w-Om]/c[w]; fit window t>=200. Plain fit = 6 frequencies (fit200); lattice fit = fitL200.
h-extrapolation: second order E=(4 r(.01)-r(.02))/3, uncertainty |E-(4 r(.02)-r(.04))/3|.
F-extrapolation (groups with F = .005,.0025): r0 = 2 r(.0025) - r(.005).
Criteria (pre-registered, see prereg document) are printed as PASS/FAIL at the end."""
import json, sys, csv, os, numpy as np
import ctrl_gen
RES = sys.argv[1]; PKG = sys.argv[2] if len(sys.argv) > 2 else 'pkg/cR3'
C1 = sys.argv[3] if len(sys.argv) > 3 else '/home/claude/v2/up/c1.jsonl'
OUT = os.environ.get('R3_OUT', '.')
FR = json.load(open(os.path.join(PKG, 'ctrl_params_R3.json')))
SETS = {k: tuple(v) for k, v in FR['sets'].items()}; GROUPS = FR['groups']
PRED = json.load(open(os.environ.get('R3_PRED', 'predictions_R3_B.json')))
HS = [0.04, 0.02, 0.01]; HELD = [0.7, 0.9, 1.1, 1.4, 1.6]
def load(path):
    d = {}
    for l in open(path):
        if l.strip(): r = json.loads(l); d[r['id']] = r
    return d
rows = load(RES); c1 = load(C1) if os.path.exists(C1) else {}
def coefs(r, fit):
    return np.array([complex(a, b) for a, b in r[fit]['c']])
def ratios(r, plain=True, Om=None, w=None):
    if plain:
        c = coefs(r, 'fit200'); return dict(up=c[2] / c[0], lo=c[1] / c[0], c0=c[0])
    f = r['fitL200']; fr = [round(x, 12) for x in f['freqs']]; c = coefs(r, 'fitL200')
    def get(x):
        v = c[fr.index(round(abs(x), 12))]; return v if x >= 0 else np.conj(v)
    return dict(up=get(w + Om) / get(w), lo=get(w - Om) / get(w), c0=get(w))
rid = lambda g, m, w, F, h: f"{g}_{m}_w{w}_F{F}_h{h}"
def hex_(S):
    E1 = (4 * S[0.02] - S[0.04]) / 3; E2 = (4 * S[0.01] - S[0.02]) / 3; return E2, abs(E2 - E1)
def order(S): return np.log2(abs(S[0.04] - S[0.02]) / abs(S[0.02] - S[0.01]))
res = {}
# ---- completeness
missing = [k for g in GROUPS for k in []]
tot = 0; bad = 0
for g, (k, Om, e, x0, v0, Fs) in GROUPS.items():
    for h in HS:
        for F in Fs:
            for w in HELD:
                for m in ['B', 'C', 'CD']:
                    tot += 1
                    if rid(g, m, w, F, h) not in rows: bad += 1
print(f'completeness: {tot - bad}/{tot} runs present; all finite: {all(r["finite"] for r in rows.values())}')
res['complete'] = bad == 0
# ---- (a) B vs frozen nonlinear Hill, plain and lattice fits, per group and F
out_a = []
for g, (k, Om, e, x0, v0, Fs) in GROUPS.items():
    for F in Fs:
        for w in HELD:
            pr = PRED[f'{g}_w{w}_F{F}']
            for s in ['up', 'lo']:
                row = [g, w, F, s]
                for plain in (True, False):
                    S = {h: ratios(rows[rid(g, 'B', w, F, h)], plain, Om, w)[s] for h in HS}
                    E, u = hex_(S); p = complex(*pr[s]); row += [abs(E - p) / abs(p) * 100, u / abs(p) * 100]
                S = {h: ratios(rows[rid(g, 'B', w, F, h)], True)['up'] for h in HS}
                row.append(order(S))
                out_a.append(row)
with open(os.path.join(OUT, 'R3_B_vs_Hill.csv'), 'w', newline='') as f:
    wr = csv.writer(f); wr.writerow(['group', 'omega', 'F', 'side', 'plain_pct', 'plain_unc', 'lattice_pct', 'lattice_unc', 'h_order_up']); wr.writerows(out_a)
print('\n(a) B vs frozen nonlinear Hill (max / median over omega, sides, F), percent')
for g in GROUPS:
    sel = [o for o in out_a if o[0] == g]
    print(f'  {g}: plain max {max(o[4] for o in sel):.4f} med {np.median([o[4] for o in sel]):.4f} | lattice max {max(o[6] for o in sel):.4f} med {np.median([o[6] for o in sel]):.4f}')
# ---- (e) observed order
ords = [o[8] for o in out_a]
okord = np.mean([1.7 <= x <= 2.3 for x in ords]); print(f'\n(e) observed h-order (B, upper sideband): range {min(ords):.2f}-{max(ords):.2f}; fraction in [1.7,2.3] = {okord:.3f}')
# ---- (b) controls vs B with F pair
def ctrl_cell(g, m, w, s, k, Om, e):
    a0, d = SETS[k]; gg = ctrl_gen.make(a0, d)
    def dd(F, h): return ratios(rows[rid(g, m, w, F, h)])[s] - ratios(rows[rid(g, 'B', w, F, h)])[s]
    rF = {h: 2 * dd(0.0025, h) - dd(0.005, h) for h in HS}
    E, u = hex_(rF); u2 = abs(rF[0.01] - rF[0.02])
    rB = {h: 2 * ratios(rows[rid(g, 'B', w, 0.0025, h)])[s] - ratios(rows[rid(g, 'B', w, 0.005, h)])[s] for h in HS}
    B0, _ = hex_(rB); rm = B0 + E
    U, Lo = gg['sb'](m, w, np.array(FR['params'][k][m])); Ub, Lb = gg['sbB'](w)
    th = abs(((U - Ub) if s == 'up' else (Lo - Lb)) / (Ub if s == 'up' else Lb)) * 100
    return abs(E) / abs(B0) * 100, th, (abs(rm) / abs(B0) - 1) * 100, np.degrees(np.angle(rm / B0)), max(u, u2) / abs(B0) * 100, B0
out_b = []
for g, (k, Om, e, x0, v0, Fs) in GROUPS.items():
    if len(Fs) < 2: continue
    for m in ['C', 'CD']:
        for w in HELD:
            for s in ['up', 'lo']:
                d_, th, amp, ph, un, B0 = ctrl_cell(g, m, w, s, k, Om, e)
                out_b.append([g, m, w, s, d_, th, amp, ph, un, d_ > 2 * un])
with open(os.path.join(OUT, 'R3_controls.csv'), 'w', newline='') as f:
    wr = csv.writer(f); wr.writerow(['group', 'model', 'omega', 'side', 'rel_diff_pct', 'theory_pct', 'amp_err_pct', 'phase_err_deg', 'unc_pct', 'resolved']); wr.writerows(out_b)
print('\n(b) controls vs B (F,h extrapolated): rel diff range %, max |sim-theory| pp, all resolved')
for g, (k, Om, e, x0, v0, Fs) in GROUPS.items():
    for m in ['C', 'CD']:
        sel = [o for o in out_b if o[0] == g and o[1] == m]
        if sel: print(f'  {g} {m}: {min(o[4] for o in sel):.2f}-{max(o[4] for o in sel):.2f}  dev {max(abs(o[4]-o[5]) for o in sel):.3f} pp  resolved {all(o[9] for o in sel)}')
# ---- (c) initial conditions vs c1 reference (S0, Om=.43, eps=.04)
def c1_B0(m, w, s):
    def val(F, h): r = c1[f'{m}_w{w}_e0.04_F{F}_h{h}']; return ratios(r)[s]
    rF = {h: 2 * val(0.0025, h) - val(0.005, h) for h in HS}; return hex_(rF)[0]
out_c = []
if c1:
    for g in [x for x in ['I1', 'I2'] if x in GROUPS]:
        for w in HELD:
            for s in ['up', 'lo']:
                ref = c1_B0('B', w, s)
                rB = {h: 2 * ratios(rows[rid(g, 'B', w, 0.0025, h)])[s] - ratios(rows[rid(g, 'B', w, 0.005, h)])[s] for h in HS}
                B0 = hex_(rB)[0]; out_c.append([g, w, s, abs(B0 - ref) / abs(ref) * 100])
        for m in ['C', 'CD']:
            for w in HELD:
                for s in ['up', 'lo']:
                    d_, th, amp, ph, un, B0 = ctrl_cell(g, m, w, s, 'S0', 0.43, 0.04)
                    ref = hex_({h: 2 * (ratios(c1[f'{m}_w{w}_e0.04_F0.0025_h{h}'])[s] - ratios(c1[f'B_w{w}_e0.04_F0.0025_h{h}'])[s]) - (ratios(c1[f'{m}_w{w}_e0.04_F0.005_h{h}'])[s] - ratios(c1[f'B_w{w}_e0.04_F0.005_h{h}'])[s]) for h in HS})[0]
                    refB = c1_B0('B', w, s)
                    out_c.append([g + '_' + m, w, s, abs(d_ - abs(ref) / abs(refB) * 100)])
    print('\n(c) initial conditions vs first-campaign reference: B ratio rel diff % (max), control error difference pp (max)')
    for g in [x for x in ['I1', 'I2'] if x in GROUPS]:
        print(f'  {g}: B {max(o[3] for o in out_c if o[0]==g):.4f} %; C {max(o[3] for o in out_c if o[0]==g+"_C"):.4f} pp; CD {max(o[3] for o in out_c if o[0]==g+"_CD"):.4f} pp')
# ---- (d) F groups: F-pair check against c1
out_d = []
if c1 and 'F01' in GROUPS and 'F02' in GROUPS:
    for m in ['C', 'CD']:
        for w in HELD:
            for s in ['up', 'lo']:
                def diff(src, F, h, g=None):
                    if src == 'c1': return ratios(c1[f'{m}_w{w}_e0.04_F{F}_h{h}'])[s] - ratios(c1[f'B_w{w}_e0.04_F{F}_h{h}'])[s]
                    return ratios(rows[rid(g, m, w, F, h)])[s] - ratios(rows[rid(g, 'B', w, F, h)])[s]
                def Br(src, F, h, g=None):
                    return ratios(c1[f'B_w{w}_e0.04_F{F}_h{h}'])[s] if src == 'c1' else ratios(rows[rid(g, 'B', w, F, h)])[s]
                def pct(dfun, bfun):
                    return abs(hex_({h: dfun(h) for h in HS})[0]) / abs(hex_({h: bfun(h) for h in HS})[0]) * 100
                std = pct(lambda h: 2 * diff('c1', 0.0025, h) - diff('c1', 0.005, h), lambda h: 2 * Br('c1', 0.0025, h) - Br('c1', 0.005, h))
                p2 = pct(lambda h: 2 * diff('c1', 0.005, h) - diff('R', 0.01, h, 'F01'), lambda h: 2 * Br('c1', 0.005, h) - Br('R', 0.01, h, 'F01'))
                p3 = pct(lambda h: (8 * diff('c1', 0.005, h) - 6 * diff('R', 0.01, h, 'F01') + diff('R', 0.02, h, 'F02')) / 3,
                         lambda h: (8 * Br('c1', 0.005, h) - 6 * Br('R', 0.01, h, 'F01') + Br('R', 0.02, h, 'F02')) / 3)
                plain01 = pct(lambda h: diff('R', 0.01, h, 'F01'), lambda h: Br('R', 0.01, h, 'F01'))
                plain02 = pct(lambda h: diff('R', 0.02, h, 'F02'), lambda h: Br('R', 0.02, h, 'F02'))
                out_d.append([m, w, s, std, p2, p3, plain01, plain02])
    with open(os.path.join(OUT, 'R3_Fcheck.csv'), 'w', newline='') as f:
        wr = csv.writer(f); wr.writerow(['model', 'omega', 'side', 'std_pair_pct', 'pair_005_01_pct', 'richardson_005_01_02_pct', 'plain_F01_pct', 'plain_F02_pct']); wr.writerows(out_d)
    print('\n(d) F dependence of the control error (percent of sideband): max |pair(.005,.01) - std pair(.0025,.005)|, max |Richardson - std|, plain error at F=.01, .02 (max |plain - std|)')
    for m in ['C', 'CD']:
        sel = [o for o in out_d if o[0] == m]
        print(f'  {m}: {max(abs(o[4]-o[3]) for o in sel):.4f} pp, {max(abs(o[5]-o[3]) for o in sel):.4f} pp, plain01 {max(abs(o[6]-o[3]) for o in sel):.4f} pp, plain02 {max(abs(o[7]-o[3]) for o in sel):.4f} pp')
# ---- (f) inversion (model B and CD) for groups with F pair
def invert(q, up, lo, w, Om):
    Aq = 1 / q
    a0 = (2 / np.pi) * np.arctan2(Aq.imag, Aq.real - 2 + w ** 2); d = Aq.imag / (w ** a0 * np.sin(np.pi * a0 / 2))
    G = d * (1j * w) ** a0 * np.log(1j * w); Ap = lambda nu: 2 - nu ** 2 + d * (1j * nu) ** a0
    return a0, d, 2 * Ap(w + Om) * up / (1j * G), -2 * Ap(w - Om) * lo / (1j * G)
out_f = []
for g, (k, Om, e, x0, v0, Fs) in GROUPS.items():
    if len(Fs) < 2: continue
    a0t, dt = SETS[k]
    for m in ['B', 'CD']:
        for w in HELD:
            def ex(fn):
                return hex_({h: 2 * fn(0.0025, h) - fn(0.005, h) for h in HS})[0]
            q = ex(lambda F, h: ratios(rows[rid(g, m, w, F, h)])['c0'] / F)
            up = ex(lambda F, h: ratios(rows[rid(g, m, w, F, h)])['up']); lo = ex(lambda F, h: ratios(rows[rid(g, m, w, F, h)])['lo'])
            a0, d, eu, el = invert(q, up, lo, w, Om)
            out_f.append([g, m, w, a0 - a0t, (d - dt) / dt * 100, eu.real, eu.imag, el.real, el.imag, (eu.real - e) / e * 100])
with open(os.path.join(OUT, 'R3_inversion.csv'), 'w', newline='') as f:
    wr = csv.writer(f); wr.writerow(['group', 'model', 'omega', 'alpha0_err', 'delta_rel_err_pct', 're_eps_up', 'im_eps_up', 're_eps_lo', 'im_eps_lo', 'eps_rel_err_up_pct']); wr.writerows(out_f)
print('\n(f) inversion, model B: max |alpha0 err|, max |delta rel err| %, max |eps rel err| % (upper), max |Im eps_up|; CD: Im eps_up range')
for g, (k, Om, e, x0, v0, Fs) in GROUPS.items():
    if len(Fs) < 2: continue
    sb = [o for o in out_f if o[0] == g and o[1] == 'B']; sc = [o for o in out_f if o[0] == g and o[1] == 'CD']
    print(f'  {g}: {max(abs(o[3]) for o in sb):.4f}, {max(abs(o[4]) for o in sb):.3f}, {max(abs(o[9]) for o in sb):.3f}, {max(abs(o[6]) for o in sb):.2e} | CD Im {min(o[6] for o in sc):+.4f}..{max(o[6] for o in sc):+.4f}')
# ---- criteria
def lat_max(gs, Fcap=1.0): return max(o[6] for o in out_a if o[0] in gs and o[2] <= Fcap)
def dev_max(gs, ms=('C', 'CD')): return max(abs(o[4] - o[5]) for o in out_b if o[0] in gs and o[1] in ms)
def resolved(gs): return all(o[9] for o in out_b if o[0] in gs)
C = {}
C['C0 complete and finite'] = res['complete'] and all(r['finite'] for r in rows.values())
if 'O25' in GROUPS:
    C['C1 Omega: B vs Hill (lattice) <= 0.2%'] = lat_max(['O25', 'O50']) <= 0.2
    C['C1 Omega: controls |sim-theory| <= 0.3 pp, resolved'] = dev_max(['O25', 'O50']) <= 0.3 and resolved(['O25', 'O50'])
if out_c:
    C['C2 IC: B ratio within 1% of reference; control errors within 0.3 pp'] = max(o[3] for o in out_c if o[0] in ('I1', 'I2')) <= 1.0 and max(o[3] for o in out_c if '_' in o[0]) <= 0.3
if out_d:
    C['C3 F: pair(.005,.01) control error within 0.1 pp of standard'] = max(abs(o[4] - o[3]) for o in out_d) <= 0.1
if 'F01' in GROUPS: C['C3 F: B vs Hill (lattice) at F=.01 <= 0.3%'] = lat_max(['F01']) <= 0.3
if 'S4' in GROUPS:
    C['C4 params: B vs Hill (lattice) <= 0.2%'] = lat_max(['S4', 'S5']) <= 0.2
    C['C4 params: controls |sim-theory| <= 0.3 pp, resolved'] = dev_max(['S4', 'S5']) <= 0.3 and resolved(['S4', 'S5'])
inv = [o for o in out_f if o[0] != 'E12' and o[1] == 'B']
C['C4 inversion: alpha0 <= .003, delta <= .5 %, eps <= 1 % (all groups with F pair except E12)'] = all(abs(o[3]) <= 0.003 and abs(o[4]) <= 0.5 and abs(o[9]) <= 1.0 for o in inv)
if 'E12' in GROUPS:
    C['C5 eps=0.12: B vs Hill (lattice) <= 0.5%'] = lat_max(['E12']) <= 0.5
    C['C5 eps=0.12: controls |sim-first-order theory| <= 2 pp'] = dev_max(['E12']) <= 2.0
C['C6 observed order in [1.7,2.3] for >= 95% of cells'] = okord >= 0.95
print('\nCRITERIA')
for k, v in C.items(): print(('PASS ' if v else 'FAIL ') + k)

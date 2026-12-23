"""Campaign R4 analysis, written before any main-run data exist; run once on the complete file.
Usage: python analysis_R4.py RESULTS.jsonl [PKGDIR]
Conventions: ratios up = c[w+Om]/c[w], lo = c[w-Om]/c[w]. 'plain' = 6-frequency fit (fitTS), 'lat' = 31-frequency lattice fit (fitLTS), TS = window start (window ends at T).
h-extrapolation, A4 (h = .04,.02,.01): second order E = (4 r(.01) - r(.02))/3, uncertainty |E - (4 r(.02) - r(.04))/3|.
h-extrapolation, T4/Z4 groups with only h = .04,.02: E = (4 r(.02) - r(.04))/3, shift |E - r(.02)|.
F-extrapolation (A4, F = .005, .0025): r0 = 2 r(.0025) - r(.005).
Criteria are those of the pre-registration document (Project: claude/R4_prereg_15dec.md)."""
import json, sys, csv, os, numpy as np
import ctrl_gen
RES = sys.argv[1]; PKG = sys.argv[2] if len(sys.argv) > 2 else 'pkg/cR4'
OUT = os.environ.get('R4_OUT', '.')
FR = json.load(open(os.path.join(PKG, 'ctrl_params_R4.json')))
SETS = {k: tuple(v) for k, v in FR['sets'].items()}; GROUPS = FR['groups']
PRED = json.load(open(os.environ.get('R4_PRED', 'predictions_R4.json')))
rows = {}
for l in open(RES):
    if l.strip(): r = json.loads(l); rows[r['id']] = r
rid = lambda g, m, w, F, h: f"{g}_{m}_w{w}_F{F}_h{h}_T{int(GROUPS[g][6])}"
def coefs(r, fit): return np.array([complex(a, b) for a, b in r[fit]['c']])
def ratios(r, ts, kind, Om, w):
    if kind == 'plain':
        c = coefs(r, f'fit{ts}'); return dict(up=c[2] / c[0], lo=c[1] / c[0], c0=c[0])
    f = r[f'fitL{ts}']; fr = [round(x, 12) for x in f['freqs']]; c = coefs(r, f'fitL{ts}')
    def get(x): v = c[fr.index(round(abs(x), 12))]; return v if x >= 0 else np.conj(v)
    return dict(up=get(w + Om) / get(w), lo=get(w - Om) / get(w), c0=get(w))
def has(g, m, w, F, h, ts): 
    k = rid(g, m, w, F, h); return k in rows and f'fit{ts}' in rows[k]
def hex3(S): E1 = (4 * S[0.02] - S[0.04]) / 3; E2 = (4 * S[0.01] - S[0.02]) / 3; return E2, abs(E2 - E1)
def hex2(S): E = (4 * S[0.02] - S[0.04]) / 3; return E, abs(E - S[0.02])
def order(S): return np.log2(abs(S[0.04] - S[0.02]) / abs(S[0.02] - S[0.01]))
C = {}
tot = len(rows); exp = 0
for g, (k, Om, e, x0, v0, Fs, T, ms, ws, hs) in GROUPS.items():
    exp += len(Fs) * len(ms) * len(ws) * len(hs)
missing = [g for g in GROUPS for (k, Om, e, x0, v0, Fs, T, ms, ws, hs) in [GROUPS[g]] for h in hs for F in Fs for w in ws for m in ms if rid(g, m, w, F, h) not in rows]
print(f'completeness: {tot} runs present, {exp} expected, missing {len(missing)}; all finite: {all(r["finite"] for r in rows.values())}')
C['R4-C0 complete and finite'] = (len(missing) == 0) and all(r['finite'] for r in rows.values())
# ================= A4: alpha0 = 0.2, long window =================
if 'A4' in GROUPS:
    k, Om, e, x0, v0, Fs, T, ms, ws, hs = GROUPS['A4']; a0, d = SETS[k]; HS = [0.04, 0.02, 0.01]
    ws = [w for w in ws if all(has('A4', 'B', w, F, h, 400) for F in Fs for h in HS)]
    out_a = []
    for ts in (400, 800):
        for F in Fs:
            for w in ws:
                if not all(has('A4', 'B', w, F, h, ts) for h in HS): continue
                pr = PRED[f'A4_w{w}_F{F}']
                for s in ('up', 'lo'):
                    S = {h: ratios(rows[rid('A4', 'B', w, F, h)], ts, 'lat', Om, w)[s] for h in HS}
                    E, u = hex3(S); p = complex(*pr[s]); out_a.append([ts, F, w, s, abs(E - p) / abs(p) * 100, u / abs(p) * 100, E])
    with open(os.path.join(OUT, 'R4_A4_B_vs_Hill.csv'), 'w', newline='') as f:
        wr = csv.writer(f); wr.writerow(['window_start', 'F', 'omega', 'side', 'pct_vs_hill', 'h_unc_pct', 'E_re']); wr.writerows([o[:6] for o in out_a])
    print('\n(A4-a) B vs frozen Hill, lattice fit, h-extrapolated, percent (max / median) by window start')
    for ts in (400, 800):
        sel = [o for o in out_a if o[0] == ts]
        if sel: print(f'  start {ts}: max {max(o[4] for o in sel):.4f} median {np.median([o[4] for o in sel]):.4f}; max h-uncertainty {max(o[5] for o in sel):.4f}')
    C['A1 B vs Hill (lattice, h-extrap) <= 0.2% for starts 400 and 800'] = bool(out_a) and max(o[4] for o in out_a) <= 0.2
    # stability between windows
    st = []
    for F in Fs:
        for w in ws:
            for s in ('up', 'lo'):
                a = [o for o in out_a if o[0] == 400 and o[1] == F and o[2] == w and o[3] == s]; b = [o for o in out_a if o[0] == 800 and o[1] == F and o[2] == w and o[3] == s]
                if a and b: st.append(abs(a[0][6] - b[0][6]) / abs(b[0][6]) * 100)
    print(f'  window 400 vs 800 (B ratio, lattice): max difference {max(st) if st else float("nan"):.4f} %')
    C['A2 window 400 vs 800 within 0.2%'] = bool(st) and max(st) <= 0.2
    # controls
    gg = ctrl_gen.make(a0, d)
    def ctrl_cell(m, w, s, ts=400):
        dd = lambda F, h: ratios(rows[rid('A4', m, w, F, h)], ts, 'plain', Om, w)[s] - ratios(rows[rid('A4', 'B', w, F, h)], ts, 'plain', Om, w)[s]
        rF = {h: 2 * dd(0.0025, h) - dd(0.005, h) for h in HS}
        E, u = hex3(rF); u2 = abs(rF[0.01] - rF[0.02])
        rB = {h: 2 * ratios(rows[rid('A4', 'B', w, 0.0025, h)], ts, 'plain', Om, w)[s] - ratios(rows[rid('A4', 'B', w, 0.005, h)], ts, 'plain', Om, w)[s] for h in HS}
        B0, _ = hex3(rB); rm = B0 + E
        U, Lo = gg['sb'](m, w, np.array(FR['params'][k][m])); Ub, Lb = gg['sbB'](w)
        th = abs(((U - Ub) if s == 'up' else (Lo - Lb)) / (Ub if s == 'up' else Lb)) * 100
        return abs(E) / abs(B0) * 100, th, (abs(rm) / abs(B0) - 1) * 100, np.degrees(np.angle(rm / B0)), max(u, u2) / abs(B0) * 100
    out_b = []
    for m in ('C', 'CD'):
        for w in ws:
            for s in ('up', 'lo'):
                if all(has('A4', mm, w, F, h, 400) for mm in (m, 'B') for F in Fs for h in HS):
                    d_, th, amp, ph, un = ctrl_cell(m, w, s); out_b.append([m, w, s, d_, th, amp, ph, un, d_ > 2 * un])
    with open(os.path.join(OUT, 'R4_A4_controls.csv'), 'w', newline='') as f:
        wr = csv.writer(f); wr.writerow(['model', 'omega', 'side', 'rel_diff_pct', 'theory_pct', 'amp_err_pct', 'phase_err_deg', 'unc_pct', 'resolved']); wr.writerows(out_b)
    print('\n(A4-b) controls vs B (window 400, plain fit; F,h extrapolated)')
    for m in ('C', 'CD'):
        sel = [o for o in out_b if o[0] == m]
        if sel: print(f'  {m}: rel diff {min(o[3] for o in sel):.2f}-{max(o[3] for o in sel):.2f} %, max |sim-theory| {max(abs(o[3]-o[4]) for o in sel):.3f} pp, all resolved {all(o[8] for o in sel)}')
    C['A3 controls |sim-theory| <= 0.3 pp and resolved (window 400)'] = bool(out_b) and max(abs(o[3] - o[4]) for o in out_b) <= 0.3 and all(o[8] for o in out_b)
    # inversion (B and CD)
    def invert(q, up, lo, w, Om_):
        Aq = 1 / q
        a0_ = (2 / np.pi) * np.arctan2(Aq.imag, Aq.real - 2 + w ** 2); d_ = Aq.imag / (w ** a0_ * np.sin(np.pi * a0_ / 2))
        G = d_ * (1j * w) ** a0_ * np.log(1j * w); Ap = lambda nu: 2 - nu ** 2 + d_ * (1j * nu) ** a0_
        return a0_, d_, 2 * Ap(w + Om_) * up / (1j * G), -2 * Ap(w - Om_) * lo / (1j * G)
    out_f = []
    for m in ('B', 'CD'):
        for w in ws:
            if not all(has('A4', m, w, F, h, 400) for F in Fs for h in HS): continue
            ex = lambda fn: hex3({h: 2 * fn(0.0025, h) - fn(0.005, h) for h in HS})[0]
            q = ex(lambda F, h: ratios(rows[rid('A4', m, w, F, h)], 400, 'plain', Om, w)['c0'] / F)
            up = ex(lambda F, h: ratios(rows[rid('A4', m, w, F, h)], 400, 'plain', Om, w)['up']); lo = ex(lambda F, h: ratios(rows[rid('A4', m, w, F, h)], 400, 'plain', Om, w)['lo'])
            a0e, de, eu, el = invert(q, up, lo, w, Om)
            out_f.append([m, w, a0e - a0, (de - d) / d * 100, eu.real, eu.imag, el.real, el.imag, (eu.real - e) / e * 100])
    with open(os.path.join(OUT, 'R4_A4_inversion.csv'), 'w', newline='') as f:
        wr = csv.writer(f); wr.writerow(['model', 'omega', 'alpha0_err', 'delta_rel_err_pct', 're_eps_up', 'im_eps_up', 're_eps_lo', 'im_eps_lo', 'eps_rel_err_up_pct']); wr.writerows(out_f)
    sb = [o for o in out_f if o[0] == 'B']; sc = [o for o in out_f if o[0] == 'CD']
    if sb: print(f'\n(A4-c) inversion, B: max |alpha0 err| {max(abs(o[2]) for o in sb):.4f}, max |delta err| {max(abs(o[3]) for o in sb):.3f} %, max |eps err| {max(abs(o[8]) for o in sb):.3f} %, max |Im eps_up| {max(abs(o[5]) for o in sb):.2e}; CD Im eps_up {min(o[5] for o in sc):+.4f}..{max(o[5] for o in sc):+.4f}')
    C['A4 inversion (B): alpha0 <= .003, delta <= .5 %, eps <= 1 %'] = bool(sb) and all(abs(o[2]) <= 0.003 and abs(o[3]) <= 0.5 and abs(o[8]) <= 1.0 for o in sb)
    ords = []
    for F in Fs:
        for w in ws:
            if all(has('A4', 'B', w, F, h, 400) for h in HS):
                for s in ('up', 'lo'):
                    ords.append(order({h: ratios(rows[rid('A4', 'B', w, F, h)], 400, 'plain', Om, w)[s] for h in HS}))
    if ords:
        fo = np.mean([1.7 <= x <= 2.3 for x in ords]); print(f'(A4-d) observed h-order (B, window 400): {min(ords):.2f}-{max(ords):.2f}; fraction in [1.7,2.3] = {fo:.3f}')
        C['A5 observed h-order in [1.7,2.3] for >= 95% of B cells'] = fo >= 0.95
# ================= T4: slow-tail test =================
def tail_table(g, w, Fs_, hs=(0.04, 0.02)):
    k, Om, e, x0, v0, _, T, ms, _, _ = GROUPS[g]; res_ = {}
    for F in Fs_:
        pr = PRED[f'{g}_w{w}_F{F}']
        for ts in (200, 400, 800, 1600):
            if not all(has(g, 'B', w, F, h, ts) for h in hs): continue
            for s in ('up', 'lo'):
                S = {h: ratios(rows[rid(g, 'B', w, F, h)], ts, 'lat', Om, w)[s] for h in hs}
                E, sh = hex2(S); p = complex(*pr[s]); res_[(F, ts, s)] = (abs(E - p) / abs(p) * 100, sh / abs(p) * 100)
    return res_
if 'T4' in GROUPS:
    t4 = tail_table('T4', 1.4, GROUPS['T4'][5]); t4b = tail_table('T4b', 1.1, GROUPS['T4b'][5])
    with open(os.path.join(OUT, 'R4_T4_tail.csv'), 'w', newline='') as f:
        wr = csv.writer(f); wr.writerow(['group', 'omega', 'F', 'window_start', 'side', 'pct_vs_hill', 'h_shift_pct'])
        for (F, ts, s), v in sorted(t4.items()): wr.writerow(['T4', 1.4, F, ts, s, f'{v[0]:.5f}', f'{v[1]:.5f}'])
        for (F, ts, s), v in sorted(t4b.items()): wr.writerow(['T4b', 1.1, F, ts, s, f'{v[0]:.5f}', f'{v[1]:.5f}'])
    print('\n(T4) B vs Hill (lattice, h-extrapolated from .04/.02), % ; rows F, columns window start 200/400/800/1600 (up | lo)')
    for label, tab, w in (('w=1.4', t4, 1.4), ('w=1.1 (T4b)', t4b, 1.1)):
        for F in sorted({k_[0] for k_ in tab}):
            line = '  '.join(f"{ts}: {tab.get((F, ts, 'up'), (np.nan,))[0]:.3f}|{tab.get((F, ts, 'lo'), (np.nan,))[0]:.3f}" for ts in (200, 400, 800, 1600))
            print(f'  {label} F={F}: {line}')
    d1600 = [t4.get((0.05, 1600, s), (np.nan,))[0] for s in ('up', 'lo')]
    print(f'  F=0.05, w=1.4, start 1600: up {d1600[0]:.3f} lo {d1600[1]:.3f}')
    if not np.isnan(d1600).any():
        if max(d1600) <= 0.3: verdict = 'TAIL HYPOTHESIS SUPPORTED'
        elif min(d1600) >= 0.6 or max(d1600) >= 0.6: verdict = 'DISCREPANCY PERSISTS (tail hypothesis rejected for the sideband ratios)'
        else: verdict = 'INCONCLUSIVE'
        print('  T-verdict:', verdict)
        C['T1 tail hypothesis: discrepancy at start 1600 <= 0.3% (both sidebands)'] = max(d1600) <= 0.3
        C['T2 persistence: discrepancy at start 1600 >= 0.6% (either sideband) [PASS = persists]'] = max(d1600) >= 0.6
    mono = all(t4.get((0.05, a, s), (np.nan,))[0] > t4.get((0.05, b, s), (np.nan,))[0] for s in ('up', 'lo') for a, b in ((400, 800), (800, 1600)))
    C['T3 monotone decay with window start at F=0.05 (400>800>1600, both sides)'] = bool(mono)
    if (0.02, 800, 'up') in t4 and (0.05, 800, 'up') in t4 and t4[(0.02, 800, 'up')][0] > 0:
        print(f'  F-scaling exponent at start 800 (upper): {np.log(t4[(0.05,800,"up")][0] / t4[(0.02,800,"up")][0]) / np.log(2.5):.2f} (report only)')
    if (0.05, 800, 'up') in t4b: C['T5 non-resonant w=1.1, F=0.05: discrepancy at start 800 <= 0.2% (both sidebands)'] = max(t4b[(0.05, 800, 'up')][0], t4b[(0.05, 800, 'lo')][0]) <= 0.2
# ================= Z4: eps = 0 carrier harmonics =================
if 'Z4' in GROUPS:
    k, Om, e, x0, v0, Fs, T, ms, ws, hs = GROUPS['Z4']; mono_all = True; z2 = True; any_ = False
    print('\n(Z4) eps = 0: relative difference of fitted carrier harmonics (k = 1,2,3) to harmonic balance, window start 400 / 800')
    for w in ws:
        pr = PRED[f'Z4_w{w}_F0.05']; H = [complex(*x) for x in pr['H']]
        for ts in (400, 800):
            dd = {}
            for h in hs:
                if has('Z4', 'B', w, 0.05, h, ts):
                    c = coefs(rows[rid('Z4', 'B', w, 0.05, h)], f'fitH{ts}'); dd[h] = [abs(c[i] - H[i]) / abs(H[i]) for i in range(3)]
            if len(dd) == 3:
                any_ = True
                print(f'  w={w} start {ts}: ' + ' | '.join(f'h={h}: ' + ' '.join(f'{x:.2e}' for x in dd[h]) for h in hs))
                mono_all &= dd[0.04][0] > dd[0.02][0] > dd[0.01][0]
                if ts == 800: z2 &= dd[0.01][0] <= 1e-3
    if any_:
        C['Z1 k=1 difference decreases monotonically as h decreases (all w, both windows)'] = bool(mono_all)
        C['Z2 k=1 difference <= 1e-3 at h=0.01, start 800'] = bool(z2)
if 'Z5' in GROUPS and 'Z4' in GROUPS and has('Z5', 'B', 1.4, 0.05, 0.005, 800) and has('Z4', 'B', 1.4, 0.05, 0.01, 800):
    H = [complex(*x) for x in PRED['Z5_w1.4_F0.05']['H']]
    dz = lambda g, h: abs(coefs(rows[rid(g, 'B', 1.4, 0.05, h)], 'fitH800')[0] - H[0]) / abs(H[0])
    print(f'  Z5: w=1.4 start 800, k=1 difference at h=0.01: {dz("Z4", 0.01):.2e}, at h=0.005: {dz("Z5", 0.005):.2e}')
    C['Z3 k=1 difference at h=0.005 smaller than at h=0.01 (w=1.4, start 800)'] = dz('Z5', 0.005) < dz('Z4', 0.01)
print('\nCRITERIA')
for kk, v in C.items(): print(('PASS ' if v else 'FAIL ') + kk)

"""Amplitude / phase split of the first-order sideband errors (follow-up to analysis_v1, same extrapolation rules).
amplitude error = |r_model| / |r_B| - 1 (percent); phase error = arg(r_model / r_B) (degrees)
uncertainty = max(|V(E2) - V(E1)|, |V(rF[0.01]) - V(rF[0.02])|), same rule as v1, V = the quantity computed from the variant values.
"""
import sys, os, json, csv
import numpy as np
import ctrl_pipeline as cp

FR = json.load(open('FREEZE.json'))
P = {k: np.array(v) for k, v in FR['params'].items()}
HELD = [0.7, 0.9, 1.1, 1.4, 1.6]; EPS = [0.02, 0.04, 0.08]; HS = [0.04, 0.02, 0.01]; FS = [0.005, 0.0025]
rows = {}
for l in open(os.environ.get('VOSB_DATA','../../data')+'/c1_results_main.jsonl'):
    if l.strip():
        r = json.loads(l); rows[r['id']] = r


def ratio(m, w, e, F, h, key):
    c = [complex(a, b) for a, b in rows[f"{m}_w{w}_e{e}_F{F}_h{h}"]['fit200']['c']]
    return c[2] / c[0] if key == 'up' else c[1] / c[0]


def variants(m, w, e, key):
    S = {(h, F): ratio(m, w, e, F, h, key) for h in HS for F in FS}
    rF = {h: 2 * S[(h, 0.0025)] - S[(h, 0.005)] for h in HS}
    E2 = (4 * rF[0.01] - rF[0.02]) / 3; E1 = (4 * rF[0.02] - rF[0.04]) / 3
    return dict(E2=E2, E1=E1, r01=rF[0.01], r02=rF[0.02])


def amp_phase(rm, rb):
    return (abs(rm) / abs(rb) - 1) * 100, np.degrees(np.angle(rm / rb))


def theory(m, w, key):
    kind = 'CD' if m == 'CDdense' else m
    Ub, Lb = cp.sb_B(w); U, Lo = cp.sb(kind, w, P[m])
    q = (U / Ub) if key == 'up' else (Lo / Lb)
    return (abs(q) - 1) * 100, np.degrees(np.angle(q))


out = []
for m in ['C', 'CD', 'CDdense']:
    for w in HELD:
        for e in EPS:
            for key in ('up', 'lo'):
                vm, vb = variants(m, w, e, key), variants('B', w, e, key)
                a2, p2 = amp_phase(vm['E2'], vb['E2'])
                a1, p1 = amp_phase(vm['E1'], vb['E1'])
                a01, p01 = amp_phase(vm['r01'], vb['r01']); a02, p02 = amp_phase(vm['r02'], vb['r02'])
                ua = max(abs(a2 - a1), abs(a01 - a02)); up = max(abs(p2 - p1), abs(p01 - p02))
                ta, tp = theory(m, w, key)
                out.append(dict(model=m, w=w, eps=e, side=key, amp_pct=a2, amp_u=ua, phase_deg=p2, phase_u=up,
                                th_amp_pct=ta, th_phase_deg=tp))
with open('results_ampphase.csv', 'w', newline='') as f:
    wr = csv.DictWriter(f, fieldnames=list(out[0].keys())); wr.writeheader(); wr.writerows(out)

print("signed amplitude error (%) / phase error (deg), simulation (+- uncertainty) vs first-order theory")
print("eps=0.04 upper sideband, and range over all eps and both sidebands")
print(f"{'model':>8} {'w':>4} | {'amp %':>8} {'+-':>6} {'th':>7} | {'phase deg':>9} {'+-':>6} {'th':>7} | amp range (all eps, sides)   phase range")
for m in ['C', 'CD', 'CDdense']:
    for w in HELD:
        sel = [o for o in out if o['model'] == m and o['w'] == w]
        o = [x for x in sel if x['eps'] == 0.04 and x['side'] == 'up'][0]
        ar = (min(x['amp_pct'] for x in sel), max(x['amp_pct'] for x in sel))
        pr = (min(x['phase_deg'] for x in sel), max(x['phase_deg'] for x in sel))
        print(f"{m:>8} {w:4.1f} | {o['amp_pct']:8.3f} {o['amp_u']:6.3f} {o['th_amp_pct']:7.2f} | {o['phase_deg']:9.3f} {o['phase_u']:6.3f} {o['th_phase_deg']:7.2f} | "
              f"[{ar[0]:7.2f},{ar[1]:7.2f}]  [{pr[0]:6.2f},{pr[1]:6.2f}]")
print("max uncertainty: amp %.3f pct points, phase %.3f deg" % (max(o['amp_u'] for o in out), max(o['phase_u'] for o in out)))
# which part dominates the total error
tot = []
for o in out:
    if o['eps'] == 0.04 and o['side'] == 'up':
        ta, tp = o['amp_pct'], np.radians(o['phase_deg'])
        tot.append((o['model'], o['w'], abs(ta), np.degrees(tp)))
print("\nphase contribution to the total relative error (eps=0.04 upper): |phase| in rad * 100 vs |amp|%")
for m, w, a, p in tot:
    print(f"{m:>8} {w:4.1f} amp {a:6.2f}%  phase {np.radians(p)*100:7.2f}% (as rad*100)")

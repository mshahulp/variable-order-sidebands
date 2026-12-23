"""Campaign R3 (other modulation frequencies, initial conditions, forcing, parameter sets, larger eps). Runner. Usage:
    python campaign.py list   STAGE            # number of runs and estimated cost
    python campaign.py run    STAGE [NPROC]    # run (resumable); appends to results_STAGE.jsonl
Stages: smoke (8 runs, a few minutes) and main (720 runs). Each finished run is one JSON line; re-running skips finished ids.
"""
import sys, json, os, time, hashlib, platform
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
T = 400.0
FROZEN = json.load(open(os.path.join(HERE, "ctrl_params_R3.json")))
SETS = {k: tuple(v) for k, v in FROZEN["sets"].items()}
GROUPS = FROZEN["groups"]          # group: [set, Omega, eps, x0, v0, [F list]]
HELD = [0.7, 0.9, 1.1, 1.4, 1.6]
HS = [0.04, 0.02, 0.01]
WINDOWS = [200.0, 300.0]


def mkid(g, m, w, F, h):
    return f"{g}_{m}_w{w}_F{F}_h{h}"


def manifest(stage):
    runs = []
    if stage == "smoke":
        sel = [("O50", "B", 1.4, 0.005), ("O50", "C", 1.4, 0.005), ("O50", "CD", 1.4, 0.005), ("I1", "B", 1.1, 0.005),
               ("S5", "B", 1.1, 0.005), ("S5", "CD", 1.1, 0.005), ("E12", "B", 0.7, 0.005), ("E12", "CD", 0.7, 0.005)]
        runs = [(g, m, w, F, 0.04) for g, m, w, F in sel]
    elif stage == "main":
        for g, (k, Om, e, x0, v0, Fs) in GROUPS.items():
            for h in HS:
                for F in Fs:
                    for w in HELD:
                        for m in ["B", "C", "CD"]:
                            runs.append((g, m, w, F, h))
    else:
        raise SystemExit("unknown stage")
    out = []
    for g, m, w, F, h in runs:
        k, Om, e, x0, v0, Fs = GROUPS[g]
        out.append(dict(id=mkid(g, m, w, F, h), group=g, set=k, model=m, w=w, eps=e, F=F, h=h, Om=Om, x0=x0, v0=v0))
    return out


def execute(r):
    import vocaputo as vc
    m, w, eps, F, h, Om = r["model"], r["w"], r["eps"], r["F"], r["h"], r["Om"]
    A0, DELTA = SETS[r["set"]]
    p = FROZEN["params"][r["set"]].get(m)
    kw = dict(delta=DELTA, alpha0=A0, eps=eps, Om=Om, F=F, w=w, x0=r["x0"], v0=r["v0"])
    t0 = time.time()
    if m == "B":
        t, x, v = vc.run(h, T, order_mod=True, **kw)
    elif m == "C":
        t, x, v = vc.run(h, T, kC=(p[0], p[1]), order_mod=False, **kw)
    elif m == "CD":
        s, c = p[2], p[3]
        t, x, v = vc.run(h, T, kC=(p[0], p[1]), dmod=(eps * float(np.hypot(s, c)), float(np.arctan2(c, s))), order_mod=False, **kw)
    el = time.time() - t0
    freqs = [w, w - Om, w + Om, w - 2 * Om, w + 2 * Om, 2 * w]
    out = dict(r)
    out.update(runtime_s=el, finite=bool(np.all(np.isfinite(x))), x_end=float(x[-1]),
               xmax_late=float(np.max(np.abs(x[t >= 200.0] - 1.0))))
    for ts in WINDOWS:
        icpt, c = vc.fit_harmonics(t, x, freqs, ts)
        mk = t >= ts
        cols = [np.ones(mk.sum())] + [f(fr * t[mk]) for fr in freqs for f in (np.cos, np.sin)]
        pred = np.column_stack(cols) @ np.concatenate([[icpt], np.ravel([[ci.real, -ci.imag] for ci in c])])
        out[f"fit{int(ts)}"] = dict(intercept=float(icpt),
                                    c=[[float(ci.real), float(ci.imag)] for ci in c],
                                    rms_resid=float(np.sqrt(np.mean((x[mk] - pred) ** 2))))
    LAT = sorted({round(abs(k * w + mm * Om), 12) for k in range(0, 4) for mm in range(-4, 5)} - {0.0})
    for ts in WINDOWS:
        icpt, c = vc.fit_harmonics(t, x, LAT, ts)
        out[f"fitL{int(ts)}"] = dict(freqs=LAT, intercept=float(icpt), c=[[float(ci.real), float(ci.imag)] for ci in c])
    return out


def main():
    cmd, stage = sys.argv[1], sys.argv[2]
    mf = manifest(stage)
    path = os.path.join(HERE, f"results_{stage}.jsonl")
    done = set()
    if os.path.exists(path):
        for line in open(path):
            try: done.add(json.loads(line)["id"])
            except Exception: pass
    todo = [r for r in mf if r["id"] not in done]
    cost = {0.04: 2.0, 0.02: 8.0, 0.01: 32.0}
    print(f"{stage}: {len(mf)} runs, {len(done)} done, {len(todo)} to do; "
          f"serial cost ~ {sum(cost[r['h']] for r in todo)/60:.0f} min (this sandbox; scale by your CPU)")
    if cmd == "list":
        return
    nproc = int(sys.argv[3]) if len(sys.argv) > 3 else 1
    meta = dict(python=platform.python_version(), platform=platform.platform(),
                code_sha256={f: hashlib.sha256(open(os.path.join(HERE, f), "rb").read()).hexdigest()[:16]
                             for f in ["vocaputo.py", "campaign.py", "ctrl_params_R3.json"]})
    json.dump(meta, open(os.path.join(HERE, f"meta_{stage}.json"), "w"), indent=1)
    import multiprocessing as mp
    ctx = mp.get_context("spawn")
    n = 0
    # longest runs first so that the pool stays busy
    todo.sort(key=lambda r: -r["h"] ** -1)
    with ctx.Pool(nproc) as pool, open(path, "a") as f:
        for out in pool.imap_unordered(execute, todo):
            f.write(json.dumps(out) + "\n"); f.flush(); n += 1
            print(f"[{n}/{len(todo)}] {out['id']} {out['runtime_s']:.0f}s finite={out['finite']}", flush=True)


if __name__ == "__main__":
    main()

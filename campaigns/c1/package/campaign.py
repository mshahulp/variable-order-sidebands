"""Campaign runner. Usage:
    python campaign.py list   STAGE            # print number of runs and estimated cost
    python campaign.py run    STAGE [NPROC]    # run (resumable); appends to results_STAGE.jsonl

Stages
    smoke : 8 runs (a few minutes). Check the machinery on your machine first.
    main  : full campaign.
Each finished run is one JSON line. Re-running skips run ids already in the file.
"""
import sys, json, os, time, itertools, hashlib, platform
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

A0, DELTA, OM, X0, V0, T = 0.6, 0.2, 0.43, 1.0, 0.0, 400.0
PARAMS = json.load(open(os.path.join(HERE, "ctrl_params.json")))   # frozen calibration
DEV = [0.8, 1.0, 1.2]
HELD = [0.7, 0.9, 1.1, 1.4, 1.6]
WINDOWS = [200.0, 300.0]          # fit-window starts (end is T)


def manifest(stage):
    if stage == "smoke":
        # development frequency only: C and CD at w=1.0 must reproduce your first smoke test bit for bit
        runs = [(m, 1.0, 0.04, 0.005, 0.02) for m in ["B", "C", "CD", "CDdense"]] + [("A", 1.0, 0.0, 0.005, 0.02)]
    elif stage == "main":
        runs = [(m, w, e, F, h)
                for h in [0.04, 0.02, 0.01]
                for F in [0.005, 0.0025]
                for e in [0.02, 0.04, 0.08]
                for w in HELD
                for m in ["B", "C", "CD", "CDdense"]]
        runs += [("A", w, 0.0, 0.005, 0.02) for w in HELD]      # unmodulated baseline
    else:
        raise SystemExit("unknown stage")
    return [dict(id=f"{m}_w{w}_e{e}_F{F}_h{h}", model=m, w=w, eps=e, F=F, h=h) for m, w, e, F, h in runs]


def execute(r):
    import vocaputo as vc
    m, w, eps, F, h = r["model"], r["w"], r["eps"], r["F"], r["h"]
    p = PARAMS.get(m)
    t0 = time.time()
    if m == "A":
        t, x, v = vc.run(h, T, delta=DELTA, alpha0=A0, eps=0.0, Om=OM, F=F, w=w, order_mod=False)
    elif m == "B":
        t, x, v = vc.run(h, T, delta=DELTA, alpha0=A0, eps=eps, Om=OM, F=F, w=w, order_mod=True)
    elif m == "C":
        t, x, v = vc.run(h, T, delta=DELTA, alpha0=A0, eps=eps, Om=OM, F=F, w=w, kC=(p[0], p[1]), order_mod=False)
    elif m in ("CD", "CDdense"):
        s, c = p[2], p[3]
        t, x, v = vc.run(h, T, delta=DELTA, alpha0=A0, eps=eps, Om=OM, F=F, w=w, kC=(p[0], p[1]),
                         dmod=(eps * float(np.hypot(s, c)), float(np.arctan2(c, s))), order_mod=False)
    el = time.time() - t0
    freqs = [w, w - OM, w + OM, w - 2 * OM, w + 2 * OM, 2 * w]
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
                             for f in ["vocaputo.py", "campaign.py", "ctrl_params.json"]})
    json.dump(meta, open(os.path.join(HERE, f"meta_{stage}.json"), "w"), indent=1)
    import multiprocessing as mp
    ctx = mp.get_context("spawn")
    n = 0
    with ctx.Pool(nproc) as pool, open(path, "a") as f:
        for out in pool.imap_unordered(execute, todo):
            f.write(json.dumps(out) + "\n"); f.flush(); n += 1
            print(f"[{n}/{len(todo)}] {out['id']} {out['runtime_s']:.0f}s finite={out['finite']}", flush=True)


if __name__ == "__main__":
    main()

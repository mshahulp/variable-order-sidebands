"""Campaign R4 (alpha0 = 0.2 with long windows; slow-tail test at omega = 1.4, F = 0.05; eps = 0 carrier check). Runner. Usage:
    python campaign.py list   STAGE            # number of runs and estimated cost
    python campaign.py run    STAGE [NPROC]    # run (resumable); appends to results_STAGE.jsonl
Stages: smoke (6 short runs, T = 800, a few minutes) and main. Each finished run is one JSON line; re-running skips finished ids.
"""
import sys, json, os, time, hashlib, platform
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
FROZEN = json.load(open(os.path.join(HERE, "ctrl_params_R4.json")))
SETS = {k: tuple(v) for k, v in FROZEN["sets"].items()}
GROUPS = FROZEN["groups"]   # group: [set, Omega, eps, x0, v0, [F], T, [models], [omegas], [h]]
WINDOWS = FROZEN["windows"]


def mkid(g, m, w, F, h, T):
    return f"{g}_{m}_w{w}_F{F}_h{h}_T{int(T)}"


def manifest(stage):
    out = []
    if stage == "smoke":
        sel = [("A4", "B", 1.1, 0.005), ("A4", "CD", 1.1, 0.005), ("T4", "B", 1.4, 0.05), ("Z4", "B", 1.4, 0.05),
               ("A4", "C", 0.7, 0.005), ("T4b", "B", 1.1, 0.05)]
        for g, m, w, F in sel:
            k, Om, e, x0, v0, Fs, T, ms, ws, hs = GROUPS[g]
            out.append(dict(id=mkid(g, m, w, F, 0.04, 800.0), group=g, set=k, model=m, w=w, eps=e, F=F, h=0.04, Om=Om, x0=x0, v0=v0, T=800.0))
    elif stage == "main":
        for g, (k, Om, e, x0, v0, Fs, T, ms, ws, hs) in GROUPS.items():
            for h in hs:
                for F in Fs:
                    for w in ws:
                        for m in ms:
                            out.append(dict(id=mkid(g, m, w, F, h, T), group=g, set=k, model=m, w=w, eps=e, F=F, h=h, Om=Om, x0=x0, v0=v0, T=T))
    else:
        raise SystemExit("unknown stage")
    return out


def execute(r):
    import vocaputo as vc
    m, w, eps, F, h, Om, T = r["model"], r["w"], r["eps"], r["F"], r["h"], r["Om"], r["T"]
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
    out = dict(r)
    out.update(runtime_s=el, finite=bool(np.all(np.isfinite(x))), x_end=float(x[-1]),
               xmax_late=float(np.max(np.abs(x[t >= T / 4] - 1.0))))
    starts = [ts for ts in WINDOWS if ts <= T / 2]
    freqs = [w, w - Om, w + Om, w - 2 * Om, w + 2 * Om, 2 * w]
    LAT = sorted({round(abs(k * w + mm * Om), 12) for k in range(0, 4) for mm in range(-4, 5)} - {0.0})
    HARM = [w, 2 * w, 3 * w, 4 * w, 5 * w]
    for ts in starts:
        icpt, c = vc.fit_harmonics(t, x, freqs, float(ts))
        out[f"fit{ts}"] = dict(intercept=float(icpt), c=[[float(ci.real), float(ci.imag)] for ci in c])
        icpt, c = vc.fit_harmonics(t, x, LAT, float(ts))
        out[f"fitL{ts}"] = dict(freqs=LAT, intercept=float(icpt), c=[[float(ci.real), float(ci.imag)] for ci in c])
        icpt, c = vc.fit_harmonics(t, x, HARM, float(ts))
        out[f"fitH{ts}"] = dict(freqs=HARM, intercept=float(icpt), c=[[float(ci.real), float(ci.imag)] for ci in c])
    stride = int(round(0.2 / h))
    out["x_dec_dt"] = 0.2
    out["x_dec"] = [float(f"{v_:.9g}") for v_ in x[::stride]]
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
    cost = {0.04: 2.0, 0.02: 8.0, 0.01: 32.0, 0.005: 128.0}
    est = sum(cost[r["h"]] * (r["T"] / 400.0) ** 2 for r in todo)
    print(f"{stage}: {len(mf)} runs, {len(done)} done, {len(todo)} to do; serial cost ~ {est/60:.0f} min (this sandbox; scale by your CPU)")
    if cmd == "list":
        return
    nproc = int(sys.argv[3]) if len(sys.argv) > 3 else 1
    meta = dict(python=platform.python_version(), platform=platform.platform(),
                code_sha256={f: hashlib.sha256(open(os.path.join(HERE, f), "rb").read()).hexdigest()[:16]
                             for f in ["vocaputo.py", "campaign.py", "ctrl_params_R4.json"]})
    json.dump(meta, open(os.path.join(HERE, f"meta_{stage}.json"), "w"), indent=1)
    import multiprocessing as mp
    ctx = mp.get_context("spawn")
    n = 0
    todo.sort(key=lambda r: -(r["T"] / r["h"]) ** 2)   # longest first
    with ctx.Pool(nproc) as pool, open(path, "a") as f:
        for out in pool.imap_unordered(execute, todo):
            f.write(json.dumps(out) + "\n"); f.flush(); n += 1
            print(f"[{n}/{len(todo)}] {out['id']} {out['runtime_s']:.0f}s finite={out['finite']}", flush=True)


if __name__ == "__main__":
    main()

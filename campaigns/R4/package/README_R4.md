# Campaign R4 (new runs): alpha0 = 0.2 with long windows; slow-tail test at omega = 1.4, F = 0.05; eps = 0 carrier check

Purpose: reviewer comments 8 and 10 (alpha0 = 0.2 outside the validated range; unexplained 0.5-1.5% difference at omega = 1.4, F = 0.05). Uses the corrected solver, unchanged (vocaputo.py sha256 prefix 49f706de36570d5a, same file as in R3). Parameters, control calibrations (those frozen on 13 Dec for R3) and the Hill predictions were frozen before any run (see the pre-registration in the Project).

Groups (105 runs):
- A4: alpha0 = 0.2, delta = 0.2, Omega = 0.43, eps = 0.04, F = 0.005 and 0.0025, T = 1600; models B, C, CD; omega = 0.7, 0.9, 1.1, 1.4, 1.6; h = 0.04, 0.02, 0.01 (90 runs)
- T4: alpha0 = 0.6, delta = 0.2, Omega = 0.43, eps = 0.04, omega = 1.4, F = 0.02, 0.035, 0.05, T = 3200, model B, h = 0.04, 0.02 (6 runs)
- T4b: the same at omega = 1.1, F = 0.05 (2 runs)
- Z4: eps = 0, F = 0.05, omega = 1.4 and 1.1, T = 1600, model B, h = 0.04, 0.02, 0.01 (6 runs)
- Z5: eps = 0, F = 0.05, omega = 1.4, T = 1600, model B, h = 0.005 (1 run; the longest single run, about 34 minutes in my sandbox)

Each result line contains the fits for several window starts and the decimated time series (dt = 0.2). Do not edit any file. Do not tune anything after looking at output.

## How to run
    cd cR4
    python3 campaign.py run smoke 3     # about 1 minute; upload results_smoke.jsonl and meta_smoke.json
    python3 campaign.py list main
    python3 campaign.py run main 30     # resumable; about 435 min serial in my sandbox; Z5 alone takes about 34 minutes, so start it early if you run several processes (the runner uses the number of workers you give)
Upload results_main.jsonl and meta_main.json (rename them cR4_results_main.jsonl and cR4_meta_main.json). Partial files are fine.

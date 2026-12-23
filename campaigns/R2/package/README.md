# Campaign package R2 v1 (alpha0 = 0.8 only)

Frozen: vocaputo.py caf9d6d1b5215340 (unchanged), ctrl_params_R.json 790e97171150344f (unchanged, set S2), campaign.py (new; checksum in meta). Do not edit any file.

Differences from package R: T = 600, fit windows from t = 300 and 400, extra fit frequencies Omega and 2 Omega, h in {0.04, 0.02, 0.01, 0.005}, only alpha0 = 0.8, delta = 0.2, eps = 0.04, F in {0.005, 0.0025}, models B, C, CD at the five held-out frequencies. 120 runs.

## Step 1: smoke test (about 1 minute)
    python3 campaign.py run smoke 3
Upload results_smoke.jsonl and meta_smoke.json.

## Step 2: main (120 runs; about 5 hours serial by my estimate, dominated by 30 runs with h = 0.005 of about 7-8 min each; about 15-20 min on 30 cores)
    python3 campaign.py list main
    python3 campaign.py run main N      # N = number of cores (30 worked before; use at least 30 so the 30 long runs start together)
Upload results_main.jsonl and meta_main.json (partial files are fine). Resumable.

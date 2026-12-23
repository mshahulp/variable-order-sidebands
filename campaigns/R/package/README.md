# Campaign package R v1 (robustness: other alpha0 / delta, larger forcing)

Same machine, same code (vocaputo.py caf9d6d1b5215340, unchanged). New: campaign.py (c30e6b5230b93c1c) and ctrl_params_R.json (790e97171150344f). Do not edit any file.

Parameter sets (Omega = 0.43, eps = 0.04 everywhere): S0 alpha0 = 0.6, delta = 0.2 (larger forcing only), S1 alpha0 = 0.4, delta = 0.2, S2 alpha0 = 0.8, delta = 0.2, S3 alpha0 = 0.6, delta = 0.5.

## Step 1: smoke test (about 1 minute)
    python3 campaign.py run smoke 4
Upload results_smoke.jsonl and meta_smoke.json. In my sandbox the four runs finish in about 5 s each.

## Step 2: main campaign (300 runs; about 70 min serial in my sandbox)
    python3 campaign.py list main
    python3 campaign.py run main N      # N = number of cores (30 worked before)
Upload results_main.jsonl and meta_main.json (partial files are fine). Resumable.

Do not tune anything after looking at output; the analysis (analysis_R.py) is fixed and is run once by me on the full file.

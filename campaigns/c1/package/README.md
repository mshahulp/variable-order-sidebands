# Campaign package v0.3.1 (matches protocol doc, pre-registered grid)

Frozen calibration: ctrl_params.json (sha256 prefix d96b8d0bf1f05c36) holds C (calibrated at omega = 1), CD (development set 0.8, 1.0, 1.2) and CDdense (oracle, fitted on 60 points in 0.7-1.6; reported only as a best-case bound). Do not edit.
Checksums of the other files: vocaputo.py caf9d6d1b5215340 (unchanged from v0.3), campaign.py 12a1afce467ac727.

## Setup
Same environment as your first smoke test. Nothing new to install.

## Step 1: smoke test (about 1 minute)
    python3 campaign.py run smoke 2
Runs B, C, CD, CDdense and the unmodulated baseline A at omega = 1.0 (a development frequency, not held out).
Upload results_smoke.jsonl and meta_smoke.json. The B, C and CD lines must match your first smoke test bit for bit (they do in my sandbox).

## Step 2: main campaign (365 runs: 4 models x 5 held-out frequencies x 3 eps x 2 F x 3 h, plus 5 baseline runs; about 85 minutes serial in my sandbox, your machine was about 3x faster)
    python3 campaign.py list main
    python3 campaign.py run main N      # N = number of cores
Cheap runs first (h = 0.04, then 0.02, then 0.01). Resumable: run the same command again after an interruption. Upload results_main.jsonl and meta_main.json, partial files are fine.

## Rules
- Do not edit vocaputo.py, campaign.py or ctrl_params.json. If something fails, send me the error text.
- Do not tune anything after looking at held-out output; the comparison is run by me, once, on the full file.

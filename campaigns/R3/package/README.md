# Campaign R3 (new runs): other modulation frequencies, initial conditions, forcing, parameter sets, larger eps

Purpose: reviewer comments 13 and 14 (coverage of Omega, initial conditions, forcing amplitude, parameter space). Uses the corrected solver, unchanged (vocaputo.py sha256 prefix 49f706de36570d5a, same file as in the v2 rerun package). Parameters, control calibrations and predictions were frozen before any run (see the pre-registration document in the Project).

Groups (720 runs; models B, C, CD; held-out omega = 0.7, 0.9, 1.1, 1.4, 1.6; h = 0.04, 0.02, 0.01):
- O25, O50: Omega = 0.25, 0.5 (alpha0 = 0.6, delta = 0.2, eps = 0.04; F = 0.005, 0.0025)
- I1, I2: other initial data (x0, v0) = (1.3, 0), (0.7, 0.2) at Omega = 0.43
- F01, F02: F = 0.01, 0.02 (Omega = 0.43)
- S4, S5: (alpha0, delta) = (0.2, 0.2) and (0.5, 1.0)
- E12: eps = 0.12

Checksums (sha256 prefix): vocaputo.py 49f706de36570d5a; campaign.py 25a28aaa3d70915e; ctrl_params_R3.json 40d42b6f5ebc8d0e. Do not edit any file.

## How to run
    cd cR3
    python3 campaign.py run smoke 3      # about 1 minute; upload results_smoke.jsonl and meta_smoke.json
    python3 campaign.py list main
    python3 campaign.py run main 30      # 30 or more cores; resumable; about 168 min serial in my sandbox
Upload results_main.jsonl and meta_main.json (rename them cR3_results_main.jsonl and cR3_meta_main.json). Partial files are fine. Do not tune anything after looking at output.

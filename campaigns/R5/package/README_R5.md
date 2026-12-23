# Campaign R5 (new runs): initial data (equilibrium, displaced, on the harmonic-balance orbit) and longer windows at omega = 1.4, F = 0.05; eps = 0 carrier; second parameter set at alpha0 = 0.2

Purpose: close the two open questions of campaign R4 (the 0.3-0.5 % sideband difference to the Hill system at omega = 1.4, F = 0.05, and the non-monotone eps = 0 carrier error at omega = 1.4) and add a second parameter set (Omega = 0.5) at alpha0 = 0.2 for model B. Same solver, unchanged (vocaputo.py sha256 prefix 49f706de36570d5a). Parameters, predictions and criteria were frozen before any run (pre-registration in the Project: claude/R5_prereg_16dec.md).

Groups (41 runs), all alpha0 = 0.6, delta = 0.2, Omega = 0.43 unless stated, model B only, omega = 1.4, F = 0.05:
- Z6: eps = 0, T = 6400, h = 0.04, 0.02, equilibrium start x0 = 1, v0 = 0 (2 runs); Z7a: x0 = 1.2, h = 0.02 (1 run); Z6o: orbit start (x0 = 0.9261, v0 = 0.3436 = the harmonic-balance orbit at t = 0), h = 0.04, 0.02 (2 runs)
- T6: eps = 0.04, T = 6400, h = 0.04, 0.02, x0 = 1 (2 runs); T6a: x0 = 1.2 (2 runs); T6o: orbit start (x0 = 0.9258, v0 = 0.3472) (2 runs)
- A6: alpha0 = 0.2, delta = 0.2, Omega = 0.5, eps = 0.04, F = 0.005 and 0.0025, T = 1600, omega = 0.7, 0.9, 1.1, 1.4, 1.6, h = 0.04, 0.02, 0.01 (30 runs)

Do not edit any file. Do not tune anything after looking at output.

## How to run
    cd cR5
    python3 campaign.py run smoke 3     # about 1 minute (5 runs); keep results_smoke.jsonl and meta_smoke.json
    python3 campaign.py list main
    python3 campaign.py run main 8      # resumable; about 350 min serial in my sandbox (the six T = 6400, h = 0.02 runs take about 35 min each; the runner starts the longest first)
Upload results_main.jsonl and meta_main.json (rename them cR5_results_main.jsonl and cR5_meta_main.json). Partial files are fine.

## Optional exploratory scripts (folder cR5_extra; not part of the frozen campaign)
prop2_tail.py (Proposition 2 column sums for |j| up to 3000), hb_convergence.py (convergence of the harmonic-balance reference in K and M), sens.py (sensitivity of the sideband ratios to a carrier shift). Each runs in minutes; the outputs I obtained are included (*_output.txt).

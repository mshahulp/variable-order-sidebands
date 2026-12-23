# Periodically modulated variable-order memory: sideband signatures in a Duffing oscillator

Code accompanying the manuscript *"Periodically modulated variable-order memory: sideband signatures in a Duffing oscillator"* (submitted to *Axioms*, MDPI; special issue: `[to be added]`).
Model: double-well Duffing oscillator with a Type III left Caputo derivative of order α(t) = α₀ + ε sin Ωt, ẍ + δ D^{α(t)}x − x + x³ = F cos ωt.

**Status.** `[Authors, affiliation, licence, repository DOI: to be added]`

## Layout

| Folder | Contents |
|---|---|
| `core/` | `vocaputo.py` (full-history solver, exact-kernel cell weights, Newton step; sha256 prefix `49f706de36570d5a`), `hill.py` (linear Hill system), `hb_nl.py` (nonlinear Hill / harmonic-balance system), `ctrl_gen.py`, `ctrl_pipeline.py` (single-order controls C, D, C+D: calibration and first-order sideband formulas) |
| `theory/` | minimal control error (Theorem 3; used by Fig. 1 via `figures/`), `corollary1.py` (Corollary 1 determinant and finite-frequency mismatch), `rem_bound.py` (Prop. 2 solvability and remainder bound), `trunc_bound.py` (truncation bounds), `prop2_tail.py` (Prop. 2 column sums for \|j\| ≤ 3000), `hb_convergence.py`, `carrier_sensitivity.py` (exploratory) |
| `campaigns/` | one folder per simulation campaign (`c1`, `R`, `R2`, `R3`, `R4`, `R5`): the run package exactly as sent to the runner (`package/`), the freeze script, the frozen predictions and the frozen analysis script |
| `analysis/` | exploratory / post-hoc analyses (inversion on campaign data, fit-leakage check, noise and parameter-uncertainty Monte Carlo, independent solver) |
| `figures/` | one script per manuscript figure, writes SVG to `figures/svg/` |
| `data/` | not committed; see `data/README.md` |
| `tests/verify.py` | checks frozen files and downloaded data against recorded checksums |

## Install

    python -m venv .venv && source .venv/bin/activate
    pip install -r requirements.txt        # numpy, scipy, matplotlib (tested: Python 3.12/3.13, numpy 2.x, scipy 1.1x, matplotlib 3.x)

## Figures (SVG)

    python tests/verify.py                 # optional: check files
    cd figures && python make_all.py       # writes figures/svg/fig1_minimal_error.svg ... fig5_control_errors.svg
    VOSB_PNG=1 python make_all.py          # also PNG previews

Needs `data/c1_results_main.jsonl` (Figs. 2–5). Fig. 3 re-runs the independent solver for the step sizes not cached in `data/` (the h = 0.005 run takes a few minutes). Text is converted to outlines (`svg.fonttype = path`), so the SVGs do not depend on installed fonts.

| Manuscript figure | Script | Data |
|---|---|---|
| Fig. 1 minimal control error vs interval width | `figures/fig1_minimal_error.py` | computed |
| Fig. 2 inversion of ε | `figures/fig2_inversion.py` | campaign 1 |
| Fig. 3 convergence of sideband ratios | `figures/fig3_convergence.py` | campaign 1 + independent solver |
| Fig. 4 spectrum | `figures/fig4_spectrum.py` | campaign 1 |
| Fig. 5 amplitude/phase errors of controls | `figures/fig5_control_errors.py` | `campaigns/c1/results_ampphase.csv` (from `analysis_v2_ampphase.py`) |

## Simulation campaigns

Each campaign was run once by the second party on their machine from `package/` (`python campaign.py run smoke N`, then `run main N`); parameters, predictions, criteria and analysis scripts were frozen and checksummed before the runs (campaigns R4 and R5: checksums listed in `tests/verify.py`). Campaigns c1, R and R2 were run with solver checksum `caf9d6d1b5215340` (`campaigns/c1/package/vocaputo.py`); R3, R4 and R5 with `49f706de36570d5a` (`core/vocaputo.py`).

Run an analysis (from the campaign folder; results file from `data/`):

    cd campaigns/R4 && PYTHONPATH=../../core python analysis_R4.py ../../data/cR4_results_main.jsonl package
    cd campaigns/R5 && PYTHONPATH=../../core python analysis_R5.py ../../data/cR5_results_main.jsonl package
    cd campaigns/R3 && PYTHONPATH=../../core python analysis_R3.py ../../data/cR3_results_main.jsonl package ../../data/c1_results_main.jsonl
    cd campaigns/c1 && PYTHONPATH=../../core python analysis_v1.py       # also analysis_v2_ampphase.py
    cd campaigns/R  && PYTHONPATH=../../core python analysis_R.py ../../data/cR_results_main.jsonl
    cd campaigns/R2 && PYTHONPATH=../../core python analysis_R2.py ../../data/cR2_results_main.jsonl

Notes:
- The scripts `freeze_R3.py`, `freeze_R4.py` (and the older freeze scripts) are kept byte-identical as the record of how the frozen predictions were produced; they read earlier-campaign parameter files from the original working folders (paths noted in the first lines) and are not meant to be re-run unchanged. The frozen outputs (`predictions_*.json`, `package/ctrl_params_*.json`) are included.
- `analysis_v1.py`, `analysis_v2_ampphase.py` and `analysis/*` had their file paths changed to relative paths for this repository; the arithmetic is unchanged.
- The package READMEs are historical records and use the term "pre-registered"; the manuscript uses "prospectively specified" (no independent registry).

## Citation

`[to be added after acceptance / DOI]`

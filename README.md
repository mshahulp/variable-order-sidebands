# Periodically modulated variable-order memory: sideband signatures in a Duffing oscillator

Code accompanying the manuscript *"Periodically modulated variable-order memory: sideband signatures in a Duffing oscillator"* (submitted to *Axioms*, MDPI; special issue: `[to be added]`).
Model: double-well Duffing oscillator with a Type III left Caputo derivative of order α(t) = α₀ + ε sin Ωt, ẍ + δ D^{α(t)}x − x + x³ = F cos ωt.

The modulation of the fractional order produces sidebands at ω ± Ω around the driving frequency. The code computes them in four ways and compares the results:

- **Full-history simulation** of the variable-order equation (`core/vocaputo.py`).
- **Harmonic-balance / Hill systems** that predict the sidebands (`core/hill.py`, `core/hb_nl.py`).
- **Fixed-order controls** (modulated stiffness, damping or memory strength) tested against the variable-order model (`core/ctrl_pipeline.py`).
- **Inversion** of α₀, the memory strength and ε from the measured spectrum.

## Layout

| Folder | Contents |
|---|---|
| `core/` | solver, Hill / harmonic-balance systems, control calibration |
| `theory/` | numerical checks of the analytical results (bounds, Hill-system solvability, minimal control error, two-frequency determinant) |
| `campaigns/` | six simulation campaigns (`c1`, `R`, `R2`–`R5`): run package, frozen predictions and analysis script for each |
| `analysis/` | additional analyses (inversion on campaign data, fit-leakage check, noise and parameter-uncertainty tests, independent solver) |
| `figures/` | one script per figure, written as SVG |
| `tests/` | checksum verification |
| `data/` | place for the results files (not stored in git; see `data/README.md`) |

## Setup

    python -m venv .venv && source .venv/bin/activate
    pip install -r requirements.txt

Requires Python 3.12 or later with NumPy, SciPy and Matplotlib.

## Quick start

Generate the figures (needs `data/c1_results_main.jsonl`):

    cd figures
    python make_all.py          # writes figures/svg/*.svg

Run a simulation campaign (example: R5, 41 runs):

    cd campaigns/R5/package
    python campaign.py run smoke 3
    python campaign.py run main 8

Analyse its results:

    cd campaigns/R5
    PYTHONPATH=../../core python analysis_R5.py ../../data/cR5_results_main.jsonl package

The other campaigns work the same way; see the `README` inside each `package/` folder. Checksums of the frozen files and of the data are checked with `python tests/verify.py`.

## Notes

- Campaigns `c1`, `R` and `R2` were run with the first solver version (`campaigns/c1/package/vocaputo.py`); `R3`–`R5` use `core/vocaputo.py`.
- The `freeze_*.py` scripts record how the predictions were generated. They refer to earlier working folders and are not meant to be re-run unchanged; the frozen outputs are included.
- Raw results are large and are kept outside git (`data/README.md` lists the files and checksums).

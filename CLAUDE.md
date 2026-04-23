# CLAUDE.md

## Project Overview

Estimating impact and value of novel syphilis diagnostics in Zimbabwe. Compares 6 diagnostic scenarios (SOC, GUD, ANC, KP, PLHIV, combined) against standard of care. Tracks care-seeking cascades, treatment outcomes, and congenital syphilis impacts.

## Key Files

| File | Purpose |
|------|---------|
| `diseases.py` | HIV + syphilis configuration |
| `interventions.py` | Diagnostic testing algorithms and treatment pathways by scenario |
| `analyzers.py` | Treatment outcomes, transmission by stage, epi time series |
| `run_sims.py` | `make_sim()`, `load_calib_pars()` |
| `run_calibrations.py` | Optuna calibration — 2000 trials |
| `run_msim.py` | Multi-sim with all surviving calibrated parameter sets |
| `run_scenarios.py` | 6 diagnostic scenarios |
| `run_network_data.py` | Network data extraction |
| `plot_fig*.py` | Main figures 1–5 + supplementary |

## Pipeline

```
run_calibrations.py  →  run_msim.py  →  run_scenarios.py  →  plot_fig*.py
```

## Running

```bash
# Calibrate
python run_calibrations.py

# Multi-sim with calibrated parameters
python run_msim.py

# Run diagnostic scenarios
python run_scenarios.py

# Generate figures
python plot_fig1.py  # (and fig2–5, supplementary)
```

## Key Outputs

- Birth outcome events, coinfection tracking, epi time series
- Treatment outcomes by scenario

## Dependencies

```
stisim>=1.5.2, starsim>=3.3.0, sciris>=3.2.9, pandas, optuna
```

## Pinned versions (manuscript results)

All submitted results and figures were generated with **STIsim v1.5.2** (commit `c5291fd`, 2026-03-31) and **Starsim v3.3.0**. If re-running any analysis, install these exact versions to reproduce results.

## Conventions

- Imports: `import starsim as ss`, `import stisim as sti`
- Data in `data/` (syphilis stages, diagnostic sensitivities, algorithm routing by scenario/year)
- Results committed to git if small (<10 MB); large calibration objects excluded

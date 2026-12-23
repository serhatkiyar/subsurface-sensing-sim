# Subsurface Sensing Simulation

Computational geophysics modeling, sensitivity analysis, and Bayesian hypothesis evaluation framework for subsurface sensing (**GPR**, **ERT**, **EMI**).

## Project Structure
- `src/gpr/` — GPR forward modeling scripts (`gprMax`)
- `src/ert_emi/` — ERT and EMI modeling scripts (`pyGIMLi`, `SimPEG`)
- `src/stats/` — Sensitivity analysis (LHS, Morris/Sobol) and Bayesian hypothesis comparison
- `params/` — Simulation input and parameter files
- `raw_data/` — Immutable reference / raw datasets
- `docs/` — Literature inventory, parameter tables, and weekly progress notes
- `outputs/` — Generated simulation outputs (excluded from Git)

## Environment Setup
Install [Miniforge](https://github.com/conda-forge/miniforge), then run:

```bash
mamba env create -f environment.yml
mamba activate subsurface-sim
```
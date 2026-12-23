# Locked Out of the City: replication code

Code for *Locked Out of the City: Housing Search Frictions and the Growth Cost of Under-Urbanisation* (BSc dissertation, University of Warwick, 2026).

The model embeds a DMP housing search block in an endogenous-growth model calibrated to the UK. The urban share drives frontier productivity growth, so frictions that hold it below its efficient level cause a permanent growth loss rather than a one-off level effect. A local welfare diagnostic derived from the free-entry envelope, D(s\*_CE) = dW_flow/ds + Ω^g, equals 0.363 at the UK calibration: positive, so the economy is under-urbanised, without solving for an implementable planner. Supply-side instruments (construction costs, matching efficiency) raise the urban share by more than bargaining-based corrections can.

**Post-submission correction.** I submitted the dissertation in April 2026. Working on it since in my own time, I found that its equilibrium solver skipped two cases the model allows, and corrected it in v2 (this branch). The dissertation also argued that supply-side reform is more robust to equilibrium selection. That argument relied on the original solver, and I no longer make it. The size ranking and D(s\*_CE) = 0.363 still hold. The dissertation itself is unchanged, and its code is tagged `v1.0-dissertation`. See the [follow-up note](https://aarushbathula.com/writing/dissertation-follow-up.html) and [`CHANGELOG.md`](CHANGELOG.md).

## Requirements

- MATLAB (tested on R2025b), base installation only.
- Dynare 6.5 on the MATLAB path.
- Tested on macOS (Apple Silicon). The code has no platform-specific paths.

## Running

From the repository root in MATLAB:

```matlab
run_all_model_outputs
```

This regenerates everything under `outputs/` in ten steps: refresh the Dynare include files, baseline IRFs, IRF robustness, welfare outputs, welfare sweeps, calibration tables, robustness tables, model audit checks, the growth-foregone figure, and the equilibrium-regimes figure (added in v2). Step 3 re-solves the Dynare model at 11 grid points and takes the longest; the calibration and sweep steps are closed-form.

To reproduce one exhibit, run its script directly:

```matlab
addpath(genpath('src'));
make_welfare_outputs
```

`outputs/` is committed, so results can be checked against the paper without running anything.

## Layout

```
run_all_model_outputs.m   full pipeline
src/config/               params.m (all calibration values and paths), Dynare staging
src/dynare/               housing_search.mod
src/helpers/              calibration inversion, matching functions, BGP and planner solvers,
                          growth wedge and the local diagnostic D(s*_CE)
src/runners/              one script per group of exhibits, called by the pipeline
src/diagnostics/          checks outside the pipeline: BGP residuals, derivative-step and
                          equilibrium-uniqueness checks, phi continuation, theta equivalence
src/maintenance/          cleanup and a console calibration report
src/generated/            Dynare include files written from params.m before each solve
outputs/                  figures and tables
```

## Exhibits

| Exhibit | Script | Output |
|---|---|---|
| IRFs to matching efficiency, construction cost and vacancy cost (Ch. 5) | `make_baseline_irfs` | `outputs/irfs/irf_{matching_efficiency,construction_cost,vacancy_cost}.pdf` |
| IRF robustness to ξ and ν (Ch. 5) | `make_irf_robustness` | `outputs/irfs/irf_robustness_{xi,nu}.pdf` |
| Growth foregone (Ch. 5.3) | `make_growth_foregone` | `outputs/irfs/growth_foregone.pdf` |
| Calibrated parameters (Ch. 4) and competitive equilibrium (Ch. 5) | `make_calibration_tables` | `outputs/calibration/implied_bgp.{csv,tex}` |
| Welfare wedge and local diagnostic (Ch. 5) | `make_welfare_outputs` | `outputs/welfare/welfare_summary.tex`, `welfare_diagnostics.tex` |
| Sensitivity of D(s\*_CE) to ξ and ν (Ch. 5, App. C) | `make_welfare_sweeps` | `outputs/welfare/sweep_{xi,nu}.tex` |
| Theta equivalence (App. A.3) | `theta_equivalence_table` | `outputs/welfare/theta_equivalence_sweep_{baseline,hosios}.{csv,tex}` |
| Calibration sweeps (App. B) | `make_calibration_tables` | `outputs/calibration/sweep_{xi_calibration,aux_calibration}.{csv,tex}` |
| Robustness to φ, ψ and matching form (App. C) | `make_robustness_tables` | `outputs/calibration/sweep_{phi,psi,matching_form}.{csv,tex}` |
| Global comparative statics across equilibrium regimes (v2) | `make_equilibrium_regimes` | `outputs/irfs/equilibrium_regimes.pdf`, `outputs/calibration/equilibrium_regimes.csv` |

The two Chapter 2 timing diagrams are drawn in the paper source, not generated here. A few tables in the paper combine or reformat columns from these files; the numbers are identical.

## Calibration

All values are set in `src/config/params.m`.

Set externally:

| Parameter | Symbol | Value | Source |
|---|---|---|---|
| Discount factor | β | 0.96 | Cooley and Prescott (1995) |
| Housing depreciation | δ_h | 0.02 | Fraumeni (1997); Bank of England (2020) |
| Match separation | δ | 0.05 | English Housing Survey (2022) |
| Matching elasticity | η | 0.50 | Petrongolo and Pissarides (2001) |
| Tenant bargaining weight | φ | 0.50 | Symmetric Nash |
| Agglomeration curvature | ψ | 0.05 | Combes and Gobillon (2015) |
| Growth scale | ν | 0.013894 | 1.24% a year UK TFP growth, 1980–2007 |
| Growth elasticity | ξ | 0.70 | Reduced-form concavity |
| Vacancy carrying cost | γ̃_V | 0.010 | Auxiliary |
| Search cost | χ̃ | 0.020 | Auxiliary |
| Congestion disutility | φ̃₀ | 0.100 | Auxiliary |

The paper reports ν rounded to 0.014.

Targets, and the parameter each identifies:

| Moment | Target | Identifies | Calibrated value |
|---|---|---|---|
| Market tightness θ\* | 0.35 | μ̄ | 0.654 |
| Urban population share s\* | 0.85 (World Bank WDI) | z₀ | 1.153 |
| Vacancy-to-stock ratio V\*/H\* | 0.07 (English Housing Survey) | κ̄_I | 51.45 |

The free-entry condition typically has two roots, a low-urbanisation trap and the calibrated equilibrium. The solver selects the higher one; `diagnostic_equilibrium_uniqueness` maps both.

The calibrated equilibrium is interior, but two bounds sit close to it: the fill rate q\* = 0.917 against the matching cap q ≤ 1 (from M = min{u·m(θ), V}), and the searcher inflow ι\* = 0.124 against the rural pool 1 − s\* = 0.15. Since v2, `locate_ce_equilibria` also solves the corner regimes where either bound binds, so larger shocks no longer appear to send the economy to the low-urbanisation root. See `CHANGELOG.md`.

## Data

No script reads data. The growth target comes from two FRED series, which are not redistributed here:

- [TFPGUKA](https://fred.stlouisfed.org/series/TFPGUKA): UK TFP growth, averaged over 1980–2007 to set the 1.24% target.
- [RTFPNAGBA632NRUG](https://fred.stlouisfed.org/series/RTFPNAGBA632NRUG): Penn World Table UK TFP level, used as a cross-check.

## Versions

- `v1.0-dissertation`: the code as submitted with the BSc dissertation (University of Warwick, 2026).
- v2 (this branch): corrected equilibrium solver and the equilibrium-regimes exhibit. The calibration, IRFs and D(s\*_CE) = 0.363 are unchanged. See `CHANGELOG.md`.

## Citation

Bathula, A. (2026). *Locked Out of the City: Housing Search Frictions and the Growth Cost of Under-Urbanisation*. BSc dissertation, University of Warwick.

## Licence

Code under the MIT License; see `LICENSE`.

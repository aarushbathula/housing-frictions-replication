# Changelog

## v2 (unreleased)

### Corrected: equilibrium solver ignored the model's two corner regimes

The model has two bounds that v1's solver treated as "no solution" instead of as regimes to solve:

1. **Matching cap.** Matches are M = min{u·m(θ), V}, so the fill rate is q ≤ 1. At the calibration q\* = 0.917, so the cap binds once θ ≤ θ̄ = 0.302 (θ\* = 0.35).
2. **Rural searcher pool.** Inflow into search satisfies 0 ≤ ι ≤ 1 − s. At the calibration ι\* = 0.124 against 1 − s\* = 0.15. When urban life stays strictly preferred (W_S > W_R) up to the bound, free entry holds as W_S ≥ W_R with ι = 1 − s.

v1 solved only the interior regime. Once a shock moved the high-urbanisation equilibrium into either corner, the solver returned only the low-s root (about 0.09). The global sensitivity diagnostics therefore made favourable shocks look like collapses into the trap. A second issue: the tightness grid (200 points on [0.01, 8]) dropped points with q ≥ 1, so roots just above θ̄ lost their bracket and were missed.

Selected equilibrium s\* (highest root), parameters varied one at a time without recalibration:

| Case | v1 | v2 | v2 regime |
|---|---|---|---|
| Baseline | 0.850 | 0.850 | interior |
| κ_I × 0.5 | 0.086 | 0.957 | rural pool exhausted |
| κ_I × 0.9 | 0.093 | 0.889 | rural pool exhausted |
| κ_I × 1.5 | 0.108 | 0.590 | interior (root missed by v1 grid) |
| μ × 1.1 | 0.094 | 0.865 | interior (root missed by v1 grid) |
| μ × 1.5 | 0.090 | 0.866 | matching cap binds |
| γ_V = 0.02 | 0.099 | 0.842 | matching cap binds |

Economic content: in the matching-cap regime the investment condition no longer depends on θ, so housing supply alone pins s and further gains in matching efficiency μ do nothing. Supply shocks (κ_I) keep moving s.

**Unchanged:** calibration (μ̄ = 0.654, z₀ = 1.153, κ̄_I = 51.45), the Dynare model and all IRFs, and the welfare diagnostic D(s\*_CE) = 0.363. The calibrated equilibrium is interior. The interior branch matches v1 to within 1.4e-10 wherever v1 found a root.

### Files

- New: `src/helpers/bgp_state.m` (single evaluator at given (s, θ) with the cap imposed), `matching_cap_threshold.m`, `ce_interior_theta.m`, `locate_ce_equilibria.m`.
- Changed: `solve_bgp_for_s.m` (same interface, built on the new helpers), `solve_ce_equilibrium.m` (selects the highest-s equilibrium across all regimes, reports `regime`), `diagnostics/phi_continuation_diagnostic.m` and `diagnostics/diagnostic_equilibrium_uniqueness.m` (use the shared solver instead of private copies).
- New exhibit: `src/runners/make_equilibrium_regimes.m` (solves the sweeps, writes `outputs/calibration/equilibrium_regimes.csv`) and `plot_equilibrium_regimes.m` (draws `outputs/irfs/equilibrium_regimes.pdf` from the CSV), step 10 of `run_all_model_outputs.m`. The committed CSV and PDF were generated with GNU Octave 8.4; regenerate in MATLAB for the final package.

### Not changed (known)

- `diagnostics/diagnostic_log_agglomeration.m` keeps its own interior-only solver. It is evaluated at the calibration point, where the bounds do not bind.
- The planner solver is untouched: the planner's θ = 3.31 is far from the cap.
- Removed the stale `outputs/welfare/phi_supply_sensitivity_summary.*` and `phi_{kappa,gamma}_*` files. They were generated with an earlier calibration (κ̄_I = 55.68) and the v1 solver, and are not reported in the dissertation. `phi_supply_sensitivity` regenerates them.
- `outputs/welfare/phi_continuation_audit*` were generated with the v1 solver. Regenerate them with `phi_continuation_diagnostic` before citing them.

## v1.0-dissertation

Code as submitted with the BSc dissertation (University of Warwick, 2026).

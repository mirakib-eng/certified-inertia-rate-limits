# GFM_RateCert

MATLAB code and saved results for the paper

> M. M. A. U. Alam, M. S. Hasan, M. E. Ahmmed, and T. A. Shikdar,
> "Preventing Instability From Parameter-Tampering Attacks in Grid-Forming Microgrids via Certified Inertia Rate Limits," manuscript, 2026.

The code shows that authentic, in-range changes of the virtual inertia of grid-forming inverters can destabilize a microgrid, computes certified rate limits on the inertia for the whole network (a parameter-dependent Lyapunov certificate solved as LMIs), and validates a screening module that enforces these limits on each inverter, in averaged and switching-level simulations.

## Requirements

| Tool | Used for |
|---|---|
| MATLAB (results produced with R2024b) | everything |
| Control System Toolbox | linear models, eigenvalue scans |
| Optimization Toolbox, Global Optimization Toolbox | attack search (SQP, MultiStart) |
| [YALMIP](https://yalmip.github.io/) | LMI modelling |
| [MOSEK](https://www.mosek.com/) 11.2 (free academic licence) | LMI solver |
| Simulink, Simscape Electrical (Specialized Power Systems) | averaged and switching-level EMT models |
| Python 3 with NumPy and SciPy (optional) | `tools/ref_model.py`, `tools/emt_check.py` (independent model checks) |

YALMIP and MOSEK are not included; install them and add them to the MATLAB path. `utils/check_environment.m` reports what it finds when the pipeline runs.

## Test systems

| Case name | System | States |
|---|---|---|
| `2inv` | two inverters feeding a common load | 37 |
| `cigreLV` | CIGRE European LV feeder, 3 inverters (islanded) | 53 |
| `cigreLV4` | CIGRE LV feeder, 4 inverters | 71 |
| `cigreLV6` | CIGRE LV feeder, 6 inverters | 107 |

Parameters are in `config/params_2inv.m` and `config/params_cigreLV*.m`; settings in `config/default_settings.m`.

## How to run

From this folder in MATLAB:

```matlab
addpath(genpath(pwd))
runtests('test_model'); runtests('test_pipeline');   % quick checks
main_run_all            % one case: set opts.caseName and opts.phases in its OPTIONS block
run_all_cases           % 2inv, cigreLV and cigreLV4, then the figures
make_figures            % figures and tables from results/ (writes results/paper/)
```

Run only one MATLAB session at a time. The 4-inverter case needs much more time and memory than the 2- and 3-inverter cases, and the 6-inverter case was run on a PC with 32 GB of memory.

## Pipeline

| Phase | Runner (`pipeline/`) | Main code | Paper |
|---|---|---|---|
| 0 | `run_phase0_model` | `model/` (VSM control, network, equilibrium, linear model) | Section III |
| 1 | `run_phase1_threat` | `phase1/` (frozen eigenvalues, Floquet map, attack search) | Sections IV, VIII-A |
| 2 | `run_phase2_local` | `phase2/` (network rate certificate, dual certificate, local rule of Kasis et al.) | Section V, VIII-B |
| 3 | `run_phase3_network` | `phase3/` (independent checks, region of the nonlinear model, load-step bounds) | Sections V–VI |
| 4 | `run_phase4_allocation` | `phase4/` (deployed limits, baselines) | Section VIII-C |
| 5 | `run_phase5_validation` | `phase5/` (screening module, period bound, attack replays) | Sections VI, VIII-C, VIII-D |

Each phase is saved to `results/<case>/phaseN.mat` together with its parameters, settings, seeds and software versions, and is checked by a gate in `tests/` before the next phase uses it.

## Additional analyses

| Script | What it computes |
|---|---|
| `phase2/cont_rate_cert.m`, `phase2/cont_rate_cert_pw.m`, `tools/s01_s10.m`, `tools/s01b.m`, `tools/s01e.m`, `tools/s01f.m` | rate certificate on the whole inertia range (exact one-variable LMIs) |
| `rev_margin_2to4.m`, `tools/rev_verify_cert.m` | a posteriori verification of the certificates of the 2- to 4-inverter systems |
| `tools/s01_perf.m`, `tools/s01_omega.m`, `tools/lg_rigorous.m` | load-step bounds (Theorem 3) and the region Ω of Proposition 3 |
| `tools/s02_check.m` | sampled, held and asynchronous updates, jitter, switching damping |
| `tools/s03_limiter.m` | current limiter with anti-windup |
| `tools/run_review_sims.m`, `tools/s_more.m`, `tools/s10_diag.m` | robustness tests and re-certification |
| `tools/s11_adaptive.m` | fast adaptive-inertia law under the module |
| `rev_ablation.m`, `rev_ablation_nl.m` | inertia-only attacks at several damping levels (linear and nonlinear) |
| `rev_6inv.m`, `tools/s16_diag.m` | 6-inverter feeder with a 50 µs module period |
| `paper/emt_validation.m` | averaged Simulink model against the MATLAB model |
| `paper/emt_switching.m`, `tools/run_review_emt.m` | switching-level model of the 2-inverter system |
| `simulink/build_GFM_microgrid.m`, `simulink/make_emt_model.m` | generate the Simulink models from the same parameters |

`legacy/` holds an earlier decentralized design that the pipeline does not use (see `legacy/README.md`).

## Saved results

`results/<case>/` contains the saved phase results (`phase0.mat` … `phase5.mat`) and the outputs of the additional analyses (`.mat`), so the figures and tables can be regenerated with `make_figures` without re-running the certificates. The figure files themselves (`results/paper/`) are not included.

## Licence

This code is released under the MIT License. See [LICENSE](LICENSE).

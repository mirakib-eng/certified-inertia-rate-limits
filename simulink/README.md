# Simulink EMT model

You don't build `GFM_microgrid.slx` by hand. `build_GFM_microgrid.m` generates it from the parameters in `params_<case>.m`.

## Make and open the model

From the `GFM_RateCert` folder:

```matlab
addpath(genpath(pwd))
make_emt_model          % solves the operating point, builds and opens the model
```

The model is saved as `simulink/GFM_microgrid.slx`. Keep the project folders on the path when you run it, because it calls `vsm_control.m`.

## See the results

- **Scopes:** press **Run** in Simulink, then double-click any of the four scopes: `Scope_Frequency_Hz`, `Scope_P_pu`, `Scope_Q_pu` or `Scope_Vc_pu`. Each shows one line per inverter.
- **Figure:** after the run, type `plot_emt_results(out)` to get the same four plots as a MATLAB figure.

## Layout

The top level shows one block per inverter (`INV1`, `INV2`), the lines, one block per load (`LOAD3`), the `[J; D]` inputs and the scope. Double-click a block to see what's inside. Each `INV` block has the `[J; D]` input, the `meas` output and a three-phase terminal. If grouping fails in your MATLAB version, the model stays flat and a warning says so; it still simulates the same way.

## What is inside

| Part | Blocks |
|---|---|
| Inverter (averaged) | 3 × Controlled Voltage Source, V-I measurement, series RL filter, shunt C, V-I measurement |
| Controller | Subsystem with a MATLAB Function block that calls `vsm_control.m`, the **same** control law as the MATLAB model, plus an integrator for its states |
| Delay | Transport Delay Td on the modulation voltages (a true delay; the MATLAB model uses a Padé approximation) |
| J and D | A constant `[J; D]` per inverter. Phase 5 replaces it with the screening module and the attack input |
| Lines | Three-phase series RL branches |
| Loads | R in parallel with Rs + jX, as in the MATLAB model |
| Logging | `meas<i>` = [ω, P, Q, \|v_c\|, θ] per inverter (timeseries), plus four scopes (frequency, P, Q, \|v_c\|) |

## Checking it against the MATLAB model

Set `opts.useSimulink = true` and run phase 0. The EMT model is simulated, and its steady state (frequency, P, Q, |V| and angles) is compared with the MATLAB equilibrium. The gate fails if they differ by more than `cfg.check.tolEMT`.

## If something goes wrong

- **"Could not set X on block Y … Available parameters: …"** — a block parameter has a different name in your MATLAB version. Send me the message.
- **Voltages don't settle** — the check tries both polarities of the voltage sources automatically. If neither works, send me the log.
- **For the paper figure**, open the model and export it with *File → Export Model to → Image* (or use `print -s`). A clean redrawn block diagram, for example in draw.io, usually looks better in a journal.
- **Manual changes are lost** whenever the model is regenerated (`make_emt_model` or the phase-0 check). Change the generator or the parameters instead.

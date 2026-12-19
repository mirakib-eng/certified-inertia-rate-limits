# legacy/ — decentralised design (not used by the pipeline)

These files implement the original **decentralised** Theorem 2 design
(per-subsystem storages with free supply rates and the coupling LMI (4)).
Phase 2's `decentral_test` shows that no block-diagonal certificate exists
for the grid-forming model with inner loops, so the pipeline now uses the
centralised network certificate (`phase2/central_rate_cert.m`).

They are kept for reference and for the planned reduced-order
(frequency-model) decentralised study. `main_run_all` does not add this
folder to the path.

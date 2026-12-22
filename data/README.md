# Frozen simulation outputs

Outputs of the scripts in `../code/`, used to regenerate every table and figure in the manuscript.
Copy them into `code/` before running the analysis scripts (see the top-level README, Sec. 4.1).

| Files | Produced by | Content |
|---|---|---|
| `B_L{5-10}_s{1-3}.npz` | `runB.py` | exact Floquet sweep, independent errors |
| `R_{shared,pair}_r*_L{5-9}_s1.npz` | `runR.py` | exact Floquet runs, correlated errors |
| `D_L*.npz`, `Q_L*.npz` | `runD.py`, `runQ.py` | local-Z recalibration, query cost |
| `C_L*.npz` | older compensation run | used only by the unpublished mitigation block of `make_figs.py` |
| `neff_table.json`, `corr_neff.json` | `neff.py`, `corr_neff.py` | gate sensitivities, n_eff |
| `bulk*.json`, `finegrid.json`, `proj*.json/npz`, `alt.json`, `rc_theory.json`, `thr_summary.npz` | `bulk*.py`, `finegrid.py`, `projfloq.py` and related checks | validity and robustness checks |
| `main_an.pkl`, `corr_results.json`, `fig5_numbers.json`, `circ_mirror.npz` | `main_an.py`, `an_corr.py`, `fig_corr.py`, `fig_circuit.py` | analysis products and figure numbers |

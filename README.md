# Code for "Circuit-Resolved Computational Breakdown in Grover's Algorithm under Systematic Gate Errors: Finite-Size Scaling and Error Correlations"

Suraj H P (PES1UG24EC221), PES University. Base paper: Dowarah et al., Phys. Rev. A 111, 042603 (2025). AI assistance (Claude) was used for the simulation code and for generating the results from that code.

All scripts run from inside `code/`. Python 3, `pip install -r requirements.txt` (numpy, scipy, matplotlib). Frozen simulation outputs (`*.npz`, `*.json`, `main_an.pkl`) are in the separate data archive; copy them into `code/` to regenerate tables and figures without re-simulating.

## Which script produces which result in the paper
| Paper item | Script(s) | Output |
|---|---|---|
| Compiled circuit, M=4L^2-6L+10 gates, Toffoli block T_n, Floquet matrix | `cg.py` | library |
| Sensitivities D_k, n_eff(L), kurtosis (Sec. 3, Table in App. B) | `neff.py` | `neff_table.json` |
| Exact long-time P0 per disorder draw (Sec. 5, Table 1, Figs 2-3) | `runB.py L R seed` | `B_L*_s*.npz` |
| Thresholds, bootstrap, control variate, M1-M4 fits | `analysis.py`, `main_an.py` | `main_an.pkl` |
| Table 1 | `gen_tables.py` | `tabI.tex` |
| Bulk leakage (Sec. 6) | `bulk.py`, `bulk2.py` | `bulk.json`, `bulk_obs.json` |
| Projected-Floquet model error (Sec. 6) | `projfloq.py` | `projfloq.json` (see note) |
| Finer-grid check | `finegrid.py` | `finegrid.json` |
| Local-Z recalibration (Sec. 6) | `runD.py` | `D_L*.npz` |
| Query cost (Sec. 6) | `runQ.py` | `Q_L*.npz` |
| Correlated errors (Sec. 7): mirror check, n_eff per error law | `corr_check.py`, `corr_neff.py` | `corr_neff.json` |
| Correlated-error Floquet runs | `runR.py L R model rho seed`; `runR_all_A.sh` (L=5-8), `runR_all_B.sh` (L=9) | `R_*.npz` |
| Correlated thresholds, bootstrap | `an_corr.py` | `corr_results.json` |
| Figs 2, 3, 4 (sweep, scaling, validity) | `make_figs.py` (+ `figstyle.py`) | `F1_sweep.pdf`, `F2_scaling.pdf`, `F3_validity.pdf` |
| Fig 1 (circuit, mirror) | `fig_circuit.py` | `Fcirc.pdf` |
| Fig 5 (correlated errors) | `fig_corr.py` | `Fcorr.pdf` |

Order to regenerate from frozen data: `python3 main_an.py; python3 gen_tables.py; python3 make_figs.py; python3 an_corr.py; python3 fig_circuit.py; python3 fig_corr.py`.
Seeds: `runB`: `default_rng(1000*L+seed)`; `runD`: `5000+10*L+3`; `runQ`: `5000+L`; `runR`: `7000*L+100*seed+offset(model,rho)`; bootstraps B=400 (seeds 21 in `main_an.py`, 31 in `an_corr.py`).

## Notes for anyone checking discrepancies
- `projfloq.py` imports a helper `gen_rabi.py` that is not in this archive, so it cannot be re-run; its frozen output `projfloq.json` is provided and is what the figures use.
- `make_figs.py` also contains an older mitigation-figure block (needs `C_L*.npz`, `D_L*.npz`, `Q_L*.npz`); its output `F4_practical.pdf` is not in the 7-page paper.
- The oracle-diffusion mirror is checked numerically (L <= 18), not proven. Correlated runs use 96, 96, 64, 48, 24 draws for L=5-9.
- Exact simulation reaches L<=10 (46 draws at L=10).

Licence: MIT (code only).

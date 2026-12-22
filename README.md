# Computational Breakdown in Grover's Algorithm under Systematic Gate Errors

**Circuit-Resolved Scaling and Correlation-Induced Detuning Cancellation**

Simulation and analysis code accompanying the manuscript of the same title.

- **Author:** Suraj H P (SRN PES1UG24EC221), Department of Electronics and Communication Engineering, PES University
- **Course:** UE24EC343AB3, *Quantum Entanglement and Quantum Computing*
- **Base paper:** S. Dowarah, C. Zhang, V. Khemani, M. Kolodrubetz, "Phases and phase transition in Grover's algorithm with systematic noise," *Phys. Rev. A* **111**, 042603 (2025), [arXiv:2406.10344](https://arxiv.org/abs/2406.10344)

---

## 1. Overview

Grover's search loses its computational power once systematic (static, coherent) gate errors exceed a threshold δ_c. The base paper locates this threshold by numerical fits. This work **computes it from the compiled circuit** and then asks how error *correlations* change it.

The model is the noisy Grover Floquet unitary G(δ) = E_s U_s E_w U_w for L qubits. The circuit is compiled into M = 4L² − 6L + 10 gates with a Toffoli cascade. Each gate carries a frozen static error δ·ε_k·Ĥ_k, with ε_k ~ U[−1, 1]. The computational transition is defined operationally by the long-time-averaged success probability crossing 1/4 (half the ideal value 1/2).

### Main results

| # | Result | Where in the manuscript |
|---|---|---|
| 1 | **Oracle–diffusion mirror:** matched gates satisfy D⁽ᵈ⁾ⱼ ≃ −D⁽ᵒ⁾ⱼ, with a residual of about 4.5·2⁻ᴸ (numerical, L ≤ 18) | Fig. 1, Sec. 3 |
| 2 | **Saturation of the effective gate number** n_eff near 16 when identical gates share one error (independent errors: n_eff grows as ~L^1.55) | Fig. 5a, Table 2 |
| 3 | **Threshold gain 1.68× [95 % CI 1.51, 1.88] at L = 9** for shared errors in full Floquet simulation (1.02× at L = 5); anticorrelated pairs lower the threshold (0.83× at L = 9) | Fig. 5b–c, Sec. 7 |
| 4 | **Parameter-free threshold** δ_c ≃ 11.32 θ / √n_eff, with n_eff computed gate by gate. Exact/predicted ratio 0.57 (L = 5) → 0.99 (L = 10) | Sec. 3, Table 1, Fig. 3 |
| 5 | The small-L deviation tracks **leakage out of the two-level subspace**, not non-Gaussian disorder | Sec. 6, Fig. 4 |
| 6 | The fitted L^(−1/2) 2^(−L/2) law matches L = 7–10 to 3.5 %, but its exponent depends on the fitting window | Sec. 5, Fig. 3 |

---

## 2. Repository layout

```
.
├── README.md
├── LICENSE                  MIT (code only)
├── requirements.txt
├── data/                    frozen simulation outputs (B_*, C_*, D_*, Q_*, R_*, *.json, main_an.pkl)
└── code/
    ├── cg.py                compiled circuit, Toffoli block, Floquet matrix
    ├── neff.py              gate sensitivities D_k, n_eff(L), kurtosis
    ├── analysis.py          models M1–M4, control variate, bootstrap
    ├── runB.py              exact Floquet sweep (independent errors)
    ├── main_an.py           finite-size analysis of the sweep
    ├── gen_tables.py        Table 1 (LaTeX)
    ├── bulk.py, bulk2.py    bulk-leakage diagnostics
    ├── projfloq.py          projected two-level Floquet model
    ├── finegrid.py          fine-grid robustness check
    ├── runD.py              local-Z recalibration
    ├── runQ.py              query-cost experiment
    ├── corr_check.py        oracle–diffusion mirror check
    ├── corr_neff.py         n_eff under correlated error laws
    ├── runR.py              exact Floquet runs, correlated errors
    ├── runR_all_A.sh        batch driver, L = 5–8
    ├── runR_all_B.sh        batch driver, L = 9
    ├── an_corr.py           correlated thresholds and bootstrap
    ├── figstyle.py          shared figure style
    ├── make_figs.py         Figs 2–4
    ├── fig_circuit.py       Fig. 1
    └── fig_corr.py          Fig. 5
```

---

## 3. Installation

Python 3.10 or later.

```bash
git clone https://github.com/SenseiSuraj24/Quantum_Entanglement_-_Quantum_Computing.git
cd Quantum_Entanglement_-_Quantum_Computing
pip install -r requirements.txt     # numpy, scipy, matplotlib
cd code                             # all scripts run from inside code/
```

---

## 4. Reproducing the results

### 4.1 Regenerate tables and figures from saved simulation output

The exact simulations are the expensive step. Their outputs (80+ files, 4.7 MB: `*.npz`, `*.json`, `main_an.pkl`) are stored in [`data/`](data/). The scripts read and write in their working directory, so copy the data next to them first:

```bash
cp ../data/* .          # from inside code/
python3 main_an.py        # thresholds, bootstrap, model fits  -> main_an.pkl
python3 gen_tables.py     # Table 1                            -> tabI.tex
python3 make_figs.py      # Figs 2, 3, 4
python3 an_corr.py        # correlated thresholds              -> corr_results.json
python3 fig_circuit.py    # Fig. 1
python3 fig_corr.py       # Fig. 5
```

### 4.2 Re-run the simulations

| Step | Command | Output |
|---|---|---|
| Sensitivities, n_eff | `python3 neff.py` | `neff_table.json` |
| Sweep over δ, independent errors | `python3 runB.py L R seed` | `B_L*_s*.npz` |
| Local-Z recalibration | `python3 runD.py L R fractions [seed]` (`fractions`: comma-separated multiples of δ_gap) | `D_L*.npz` |
| Query cost | `python3 runQ.py L R` | `Q_L*.npz` |
| Bulk leakage | `python3 bulk.py; python3 bulk2.py` | `bulk.json`, `bulk_obs.json` |
| Fine-grid check | `python3 finegrid.py` | `finegrid.json` |
| Mirror and n_eff, correlated laws | `python3 corr_check.py; python3 corr_neff.py` | `corr_neff.json` |
| Correlated Floquet runs | `python3 runR.py L R model rho seed`, or `bash runR_all_A.sh`, `bash runR_all_B.sh` | `R_*.npz` |

`model` is `shared` or `pair`; `rho` is the pair correlation (ρ = ±1, ±0.5).

### 4.3 Mapping from manuscript to code

| Manuscript item | Script(s) |
|---|---|
| Compiled circuit, Floquet unitary (Sec. 2) | `cg.py` |
| Sensitivities, n_eff, kurtosis (Sec. 3, Table 2) | `neff.py` |
| Threshold models M1–M4, control variate (Sec. 3–4) | `analysis.py`, `main_an.py` |
| Table 1 | `gen_tables.py` |
| Figs 2–3 (sweep, finite-size scaling) | `runB.py`, `make_figs.py` |
| Fig. 4, bulk leakage and model validity (Sec. 6) | `bulk.py`, `bulk2.py`, `projfloq.py`, `make_figs.py` |
| Query cost, local-Z recalibration (Sec. 6) | `runQ.py`, `runD.py` |
| Fig. 1, circuit and mirror (Sec. 3) | `fig_circuit.py` |
| Fig. 5, correlated errors (Sec. 7) | `runR.py`, `corr_neff.py`, `an_corr.py`, `fig_corr.py` |

---

## 5. Reproducibility details

- **Seeds.** `runB`: `default_rng(1000·L + seed)`. `runD`: `5000 + 10·L + 3`. `runQ`: `5000 + L`. `runR`: `7000·L + 100·seed + offset(model, ρ)`. Bootstrap: B = 400, seed 21 in `main_an.py` and 31 in `an_corr.py`.
- **Disorder draws.** Independent-error sweep: 350, 350, 300, 230, 120, 46 for L = 5–10. Correlated runs: 96, 96, 64, 48, 24 for L = 5–9.
- **Validation of the circuit.** The Toffoli block equals C^(n−1)X for n ≤ 8; the noiseless compiled Floquet operator equals ideal Grover for L ≤ 8; the spectral long-time average agrees with a direct time average.
- **Estimator.** Mean success probabilities use a control variate with an analytically known expectation; a paired bootstrap resamples whole disorder realisations.

---

## 6. Scope and limitations

- Exact simulation reaches L ≤ 10 (46 draws at L = 10) and, for correlated errors, L ≤ 9 (24 draws at L = 9). These sizes cannot fix the asymptotic exponent of n_eff(L).
- The oracle–diffusion mirror is verified numerically for L ≤ 18. It is **not proven**.
- The correlated error laws (shared and paired offsets) are **assumed models**, not hardware measurements. The reported gain is a first-order effect on the detuning and holds only while the two-level picture holds.
- The success-probability criterion 1/4 is an **operational crossover**. It is not a proven loss of quadratic speed-up.
- Errors are static; drifting or stochastic errors are not studied.

### Known issues

- `projfloq.py` imports a helper `gen_rabi.py` that is not in this repository, so it cannot be re-run. Its saved output `projfloq.json` is what the figures use.
- `make_figs.py` also contains an older mitigation-figure block that needs `C_L*.npz`, `D_L*.npz` and `Q_L*.npz`. Its output (`F4_practical.pdf`) is not part of the manuscript.

---

## 7. AI-use statement

AI assistance (Claude, Anthropic) was used for the simulation code and for generating the results from that code.

## 8. Citation

If you use this code, please cite the manuscript (link to be added) and the base paper above.

## 9. Licence

MIT, covering the code only. See [`LICENSE`](LICENSE).

# Technical Audit, Solver Patches, and Convergence Analysis for PC-004850

**Problem:** `PC-004850` — *Energy partition in single-X-line collisionless magnetic reconnection* (posed in Ji et al., *Space Sci. Rev.* 219, 76, 2023, arXiv:2307.07109; restated as open in Nakamura et al., *Space Sci. Rev.*, 2025, arXiv:2407.09670, Sec. 2.4).
**Claim:** Partial result (complete 512-run archive audit, 6 diagnosed bugs with patched-solver verification, 118 full-resolution + 41 early-step convergence/ablation controls, and negative nonthermal-tail finding). Full `PC-004850` remains open.

---

## 1. Shared Solver Lineage and Scope

The archive solver `data/solve.cpp.gz` (`10,803` bytes raw, `md5 = 09cf10e29988011193c770e57b33f8a9`) is **byte-identical** to the shared relativistic spectral-Maxwell PIC baseline (`fam03`) used in sibling Physics Commons submissions:
- `PC-8963` (`#7317`) — 3D spanwise reconnection baseline (`wave = false`, `nz > 1`),
- `PC-755` (`#7336`) — Alfvénic heating partition (`wave = true`, `Ti/Te ∈ {1, 3}`),
- `PC-4227` (`#7345`) — imbalanced Alfvénic heating partition (`wave = true`, `Ti/Te = 1`),
- `PC-3172` (`#7366`) — low-beta reconnection domain-size scaling (`wave = false`, `nx = 64(a+1)`).

This submission audits the `PC-4850` double Harris-sheet branch (`wave = false`, `nx = 128`, `ny = 64`, `nz = 1`, `dx = 0.125`, `dt = 0.04`, `B0 = 0.12`, `delta = 0.65`, `ns = 2.0`, `pert = 0.08`, `mi/me = 25`, `Ti/Te = 1`, `guide ∈ {0.0, 0.3, 1.0, 2.0}`, `beta ∈ {0.04, 0.40}`, `t_end = 133.32 = 16 Ω_ci⁻¹`). In code units (`c = ε₀ = μ₀ = m_i = q_i = n_up = 1`), `d_i = 1.0`, `d_e = 0.2`, `dx = 0.625 d_e`, `Lx = 16 d_i`, `Ly = 8 d_i`, `v_Ai = 0.12 c`, `Ω_ci = 0.12`, `ω_pe = 5.0` (upstream) to `8.66` (sheet center), `ω_pe,max dt = 0.346`, and upstream Debye resolution is `dx/λ_De = 10.42` (`beta = 0.04`) and `3.29` (`beta = 0.40`).

`data/solve_fixed.cpp.gz` (`sha256 = 47d3b9e4286fafcc5a3e3db3085317d577cc4d54cda0a2e2f0a938ccf3b8f5ba`) reproduces `solve.cpp` to `0.00e+00` on all 18 printed observables at `t = 4.16` (`c = 0, ppc = 32, rep = 1`) when all fix flags are disabled (`gauss`/`divB` differ at `3.8e-20`/`3.4e-19` FMA rounding).

---

## 2. Unit Verification and Archive Invariants

Compiled unit checks of the core Boris/Maxwell operators (stored in `data/controls.json.gz`):
- Relativistic Boris cyclotron rotation (`T = 1.0`, `N = 25` vs `50`, `q = -1`, `m = 0.04`, `B = 0.5`): `boris_conv_ratio = 3.8946` (asymptotic 2nd-order `4.0`), `boris_max_dgamma_rel = 2.1171e-16`.
- Relativistic `E × B` drift (`v_target = 0.05`, 1000 steps): `ExB_vx = 0.05000194`, `max|v_y| = 9.7531e-07`.
- Vacuum spectral Maxwell dispersion (`t = 10.0`, 250 steps): `phase_err = 2.7577e-15`.
- `relDriftFactor(T/m)` exact 1D quadrature (`<v_z>/v_drift` for `u ~ N(0, √(T/m) I₃)`): `0.99047` (`T/m = 0.01`), `0.97283` (`T/m = 0.0312`, sheet center `beta = 0.04, mi/me = 25`), `0.91914` (`T/m = 0.1248`, `mi/me = 100`).

Archive integrity across `data/results_0.json.gz`–`data/results_3.json.gz` (**512/512 complete**, `failed = 0`, `16,896` snapshots, zero `NaN`/`Inf`, `32` realizations per `(case, ppc)` stratum):
- `max_gauss = 1.7482e-18`, `max_divB = 5.2133e-18` (bound `1e-17` in verifier),
- `max_etot_resid = 1.0240e-10`, `max_rand_resid = 1.0000e-11`,
- `max_spec_drift = 4.3591e-08`, spectrum density sums in `[1.728860, 1.729472]` vs analytic `1.729186`,
- `max_dP = 1.8663e-05` (`ppc = 16` max `dP_x = 1.790e-05`, `ppc = 32` max `dP_x = 1.302e-05`),
- `flux_range(0)` matches analytic `e = 1.15` value `0.0558773507` to `1.0361e-11` across all 512 runs.

All 118 full-resolution + 41 early-step control runs in `data/controls.json.gz` satisfy `max_gauss = 1.3056e-18`, `max_divB = 6.2848e-18`, `max_work_err = 1.0000e-11`, and `max_epar_eperp_err = 1.0000e-12` (JSON printout precision limit).

---

## 3. Six Diagnosed Defects and Verified Patches

1. **Silent `1.15×` 2D seed inflation (`fix_e`):** Line 62 of `solve.cpp` sets `e = 1 + 0.15 cos(z)`. When `nz = 1`, `z = 0` so `e = 1.15`, silently boosting `pert` from the recorded `0.08` to `0.092` (`pert_eff² = 1.3225×`). Analytic `flux_range(0)` with Gaussian filter `f_pert = exp(-0.5 dx²(k_x²+k_y²)) = 0.99399418` is `0.0558773507` (`e = 1.15`, exact match to all 512 archive runs) vs `0.0485890006` (`e = 1.00`). Unlike `PC-3172` (`#7366`), `PC-4850` fixes `nx = 128, ny = 64` so `k_y/k_x = 2` does not blow up with `Lx`, yet `fix_e = 1` reduces `t = 133.32` `|dEb|` by **`14–18%`** across all 8 cases (e.g., `c = 0`: `-4.181e-4 → -3.594e-4`; `c = 3`: `-7.613e-5 → -6.287e-5`; `c = 7`: `-6.120e-5 → -5.145e-5`).
2. **Missing perturbation current `J_pert = curl(δB)` at `t = 0` (`fix_jpert`):** The equilibrium drift carries `curl(B_eq)_z = (B0/δ) sin(Y) sech²(...)` but omits `(curl δB)_z = B0·pert·(k_x + k_y²/k_x) cos(X) sin(Y) e`. Analytic step-1 loss is `-0.5 <(curl δB)²> dt² = -9.2853e-08`. Across all 8 cases (`early_ablations`), adding `J_e,pert = f_pert (curl δB)_z` slashes step-1 `dEe(0.04)` by **`5.3–6.2×`** (`c = 0`: `1.090e-07 → 1.769e-08`; `c = 4`: `1.124e-07 → 2.133e-08`; difference `9.13e-08` matches `9.29e-08` to `1.7%`) and `t = 0.40` `dEk_e` by **`2.76×`** (`c = 0`) to **`4.59×`** (`c = 4`).
3. **Relativistic thermal drift dilution of `J_eq` and `f·sinc²` filter floor (`fix_jrel`):** Sampling `u ~ N(0, √(T_s/m_s) I₃)` and Lorentz-boosting gives `<v_z>/v_drift = 1 - (1/3) E[u²/(1+u²)] < 1` (`0.9728` at sheet center for `mi/me = 25`, `0.9191` for `mi/me = 100`). Combined with the `f(k) sinc²(k dx/2)` deposition mismatch between filtered `J` and unfiltered `B_k` in Ampère's law (`dEb₁ = -1.0146e-07` at `dx = 0.125, dt = 0.04`), this drives a `pert = 0` step-1 magnetic loss matching analytic predictions within `0.3–3.4%`:
   - `c = 0, mi/me = 25, dt = 0.04`: `dEb(0.04) = -1.767e-07 → -1.039e-07` with `fix_jrel = 1` (floor `-1.015e-07`), `dEb(0.40): -6.251e-06 → -3.451e-06`.
   - `c = 4, mi/me = 25, dt = 0.04`: `dEb(0.04) = -2.046e-07 → -1.042e-07`, `dEb(0.40): -6.921e-06 → -2.920e-06`.
   - `c = 0, mi/me = 100, dt = 0.02`: `dEb(0.04) = -8.146e-08 → -2.823e-08` (floor `-2.537e-08`, `2.89×` smaller).
   - `c = 4, mi/me = 100, dt = 0.02`: `dEb(0.04) = -9.619e-08 → -2.806e-08` (`3.43×` smaller).
   - Combined `allfix` (`fix_e = fix_jpert = fix_jrel = 1`, `c = 0`): `dEb(0.04): -2.711e-07 → -1.057e-07` (`2.56×`), `dEe(0.04): +1.090e-07 → +1.133e-08` (`9.62×`).
4. **Exact pair-cancellation jump in `bulk`/`random`:** Opposite thermal draws placed at identical `r` cancel thermal momentum identically at `t = 0` only, then turn on 2D CIC bulk shot noise `ΔE_bulk,shot = (2/3)<nT_s>/ppc` (using `∫ W² dx dy = (2/3)² = 4/9`) as soon as pairs separate (`t < 1`). Predicted `dB(16) − dB(32)` is `3.034e-05` (`beta = 0.04`) and `5.734e-05` (`beta = 0.40`); observed ion shifts match `1.004–1.133×` (`beta = 0.04`) and `0.992–1.035×` (`beta = 0.40`), while electrons show `0.935–0.958×` and `0.830–0.837×` (Debye shielding at `dx/λ_De = 3.29`). Setting `no_pair_cancel = 1` eliminates the `t = 0 → 1` jump (`c = 0`: `dBi = +2.24e-07` vs `+1.69e-05` paired; `c = 4`: `-2.12e-06` vs `+3.61e-05`) and at `t = 133.32` directly matches the archive Richardson `ppc → ∞` `dBi`/`dBe` across all 4 corner regimes:
   - `c = 0`: unpaired `(-1.432e-05, +3.407e-06)` vs Richardson `(-1.584e-05, +3.319e-06)`,
   - `c = 3`: unpaired `(+1.784e-05, +1.276e-05)` vs Richardson `(+2.087e-05, +1.375e-05)`,
   - `c = 4`: unpaired `(-1.965e-05, +1.787e-06)` vs Richardson `(-2.284e-05, +3.500e-06)`,
   - `c = 7`: unpaired `(+1.198e-05, +9.737e-06)` vs Richardson `(+1.345e-05, +1.207e-05)`.
5. **Legacy staggered `JdotE` and diagnostic cautions:** Trapezoidal `∫ J·E dt` for electrons has the **wrong sign in 8/8 archive regimes** (ranging from `-1.55×` `dEk_e` at `c = 0` to **`-17.51×`** at `c = 6` and **`-17.31×`** at `c = 7`) and scales as `1/ppc` (`1.89–3.37×`). `solve_fixed.cpp.gz` replaces this with exact half-kick Boris work (`v_eff = 0.5[(u_0+u_-)/(γ_0+γ_-) + (u_++u_1)/(γ_++γ_1)]`), matching `dEk_s` to `<= 1.00e-11` and satisfying `work_epar + work_eperp = work_exact` to `<= 1.00e-12` (removing the `O(dt)` pre-rotation `v_-` bias noted in `PC-755`/`PC-4227` and `PC-3172 #7366`). Moreover, `corr(dF/dt, Ez_sheet_mean)` is negative at `c = 0` (`-0.214`) and `c = 1` (`-0.200`), and peak electron `jet_max` scales as `1/√ppc` (ratio `1.310–1.424` vs `√2 = 1.414`), diagnosing cell shot noise rather than outflow jets.
6. **Non-Jüttner `tail_frame(0)` asymmetry and `Ly = 8 d_i` lobe `beta` inflation** (consistent with `PC-3172 #7366`): Because `e_rel = (γ - 1) m_e c² < (1/2) m_e u²` for electrons (`m_e c² = 0.04`) while ions (`m_i c² = 1.0`) are non-relativistic, the initial `tail_frame` threshold `max(6 T_up, B0²/2)` yields `Te0 = 2.635e-05` vs `Ti0 = 4.078e-05` (`beta = 0.04`) and `1.334e-04` vs `2.309e-04` (`beta = 0.40`) — reproduced by relativistic-Gaussian Monte Carlo (`2.51e-05` / `4.35e-05` and `1.30e-04` / `2.20e-04`). Meanwhile, `Ly = 8 d_i` and `δ = 0.65 d_i` give `1/(k_y δ) = 1.9588`, `a(0) = sech²(1.9588) = 0.07648`, and `B_x(0)²/B0² = 0.92352`, inflating midplane reconnecting beta to **`β_lobe,rec = 0.1261`** (`3.15×` nominal `0.04`; total-field `β_lobe,tot = {0.1261, 0.1149, 0.0606, 0.0237}`) and **`0.5159`** (`1.29×` nominal `0.40`; `β_lobe,tot = {0.5159, 0.4701, 0.2477, 0.0968}`).

---

## 4. Complete 512-Run Archive Table (`t = 0 → 133.32`) and `1/ppc` Extrapolation

### 4.1 Raw Archive Strata (`n = 32` realizations per row)

| `c` | `g` | `β_nom` | `ppc` | `dEb` | `dEe` | `dEtot` | `dEtot/|dEb|` | `R²` | `dEk_i` | `dEk_e` | `ki/ke` | `dF` (`%up`) | `rmax/Bxa²` | `∫J·E_e` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0 | 0.0 | 0.04 | 16 | -4.434e-4 | +2.575e-5 | +8.752e-5 | 19.7% | 0.99984 | +2.610e-4 | +2.442e-4 | 1.068 | +0.01527 (8.14%) | 0.0221 | -1.105e-3 |
| 0 | 0.0 | 0.04 | 32 | -4.249e-4 | +1.303e-5 | +4.364e-5 | 10.3% | 0.99974 | +2.441e-4 | +2.114e-4 | 1.155 | +0.01394 (7.43%) | 0.0199 | -3.273e-4 |
| 1 | 0.3 | 0.04 | 16 | -4.290e-4 | +2.521e-5 | +8.619e-5 | 20.1% | 0.99982 | +2.630e-4 | +2.270e-4 | 1.159 | +0.01575 (8.39%) | 0.0216 | -1.080e-3 |
| 1 | 0.3 | 0.04 | 32 | -4.190e-4 | +1.260e-5 | +4.284e-5 | 10.2% | 0.99979 | +2.515e-4 | +1.977e-4 | 1.272 | +0.01495 (7.97%) | 0.0209 | -3.722e-4 |
| 2 | 1.0 | 0.04 | 16 | -1.915e-4 | +3.093e-5 | +7.849e-5 | 41.0% | 0.99996 | +1.136e-4 | +1.255e-4 | 0.906 | +0.00963 (5.13%) | 0.0124 | -1.598e-3 |
| 2 | 1.0 | 0.04 | 32 | -1.954e-4 | +1.586e-5 | +3.947e-5 | 20.2% | 0.99977 | +1.122e-4 | +1.068e-4 | 1.050 | +0.00893 (4.76%) | 0.0153 | -7.687e-4 |
| 3 | 2.0 | 0.04 | 16 | -6.964e-5 | +3.367e-5 | +1.345e-4 | **193.1%** | 0.99969 | +4.056e-5 | +1.299e-4 | **0.312** | +0.00713 (3.80%) | 0.0129 | -1.260e-3 |
| 3 | 2.0 | 0.04 | 32 | -7.736e-5 | +1.789e-5 | +6.795e-5 | **87.8%** | 0.99946 | +4.247e-5 | +8.494e-5 | **0.500** | +0.00656 (3.50%) | 0.0136 | -5.731e-4 |
| 4 | 0.0 | 0.40 | 16 | -3.008e-4 | +3.640e-5 | +8.152e-5 | 27.1% | 0.99975 | +1.924e-4 | +1.536e-4 | 1.253 | +0.01121 (5.97%) | 0.0149 | -1.876e-3 |
| 4 | 0.0 | 0.40 | 32 | -2.898e-4 | +1.812e-5 | +4.096e-5 | 14.1% | 0.99974 | +1.793e-4 | +1.333e-4 | 1.345 | +0.01077 (5.74%) | 0.0143 | -9.428e-4 |
| 5 | 0.3 | 0.40 | 16 | -3.108e-4 | +3.757e-5 | +8.067e-5 | 26.0% | 0.99985 | +2.054e-4 | +1.485e-4 | 1.384 | +0.01467 (7.82%) | 0.0193 | -1.882e-3 |
| 5 | 0.3 | 0.40 | 32 | -3.070e-4 | +1.872e-5 | +4.047e-5 | 13.2% | 0.99960 | +1.971e-4 | +1.317e-4 | 1.497 | +0.01358 (7.24%) | 0.0191 | -9.168e-4 |
| 6 | 1.0 | 0.40 | 16 | -1.646e-4 | +4.873e-5 | +7.691e-5 | 46.7% | 0.99996 | +1.082e-4 | +8.458e-5 | 1.280 | +0.01073 (5.72%) | 0.0122 | -2.669e-3 |
| 6 | 1.0 | 0.40 | 32 | -1.755e-4 | +2.464e-5 | +3.841e-5 | 21.9% | 0.99989 | +1.085e-4 | +8.072e-5 | 1.345 | +0.00978 (5.21%) | 0.0124 | -1.414e-3 |
| 7 | 2.0 | 0.40 | 16 | -5.068e-5 | +5.078e-5 | +1.240e-4 | **244.6%** | 0.99988 | +3.072e-5 | +9.315e-5 | **0.330** | +0.00820 (4.37%) | 0.0116 | -2.225e-3 |
| 7 | 2.0 | 0.40 | 32 | -6.457e-5 | +2.604e-5 | +6.370e-5 | **98.6%** | 0.99968 | +3.594e-5 | +6.629e-5 | **0.542** | +0.00687 (3.66%) | 0.0118 | -1.147e-3 |

### 4.2 Richardson `1/ppc` Extrapolation (`2 X₃₂ − X₁₆`, archive)

| `c` | `g` | `β_lobe,rec` | `|dEb|` | `Bi/|dEb|` | `Be/|dEb|` | `Ri/|dEb|` | `Re/|dEb|` | `Ti/ki` | `Te/ke` | `ki/ke` (`± stat SE`) | `dEt(16)/dEt(32)` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0 | 0.0 | 0.1261 | 4.063e-4 | -0.039 | +0.008 | +0.598 | +0.431 | +0.059 | +0.202 | 1.272 ± 0.015 | 2.0058 |
| 1 | 0.3 | 0.1261 | 4.089e-4 | +0.016 | +0.016 | +0.571 | +0.396 | +0.080 | +0.166 | 1.424 ± 0.014 | 2.0121 |
| 2 | 1.0 | 0.1261 | 1.992e-4 | +0.107 | +0.061 | +0.449 | +0.382 | +0.079 | +0.088 | 1.256 ± 0.014 | 1.9888 |
| 3 | 2.0 | 0.1261 | 8.507e-5 | +0.245 | +0.162 | +0.276 | +0.308 | +0.006 | -0.109 | **1.110 ± 0.028** | 1.9793 |
| 4 | 0.0 | 0.5159 | 2.787e-4 | -0.082 | +0.013 | +0.678 | +0.393 | +0.172 | +0.463 | 1.469 ± 0.024 | 1.9905 |
| 5 | 0.3 | 0.5159 | 3.033e-4 | -0.039 | +0.018 | +0.661 | +0.361 | +0.222 | +0.461 | 1.643 ± 0.024 | 1.9935 |
| 6 | 1.0 | 0.5159 | 1.863e-4 | +0.029 | +0.060 | +0.555 | +0.353 | +0.328 | +0.308 | 1.416 ± 0.023 | 2.0023 |
| 7 | 2.0 | 0.5159 | 7.846e-5 | +0.171 | +0.154 | +0.353 | +0.349 | +0.279 | -0.006 | **1.044 ± 0.037** | 1.9462 |

All `± stat SE` values above are **statistical sampling errors only** (from `n = 32` paired realizations per stratum at fixed `dx = 0.125`, `dt = 0.04`, `ppc ∈ {16, 32}`); they do **not** include `1/ppc` truncation/nonlinearity, `pert = 0` baseline offset, solver-flag differences (`orig` vs `fix`), single-seed control variance, or `dx` discretization error. At `guide = 2.0`, naive `ppc = 16, 32` archive numbers report negative `dRi` and `ki/ke = 0.31–0.54`, and removing `O(1/ppc)` self-heating reverses this spurious electron-favored artifact upward (`ki/ke = 1.044 ± 0.037` stat at `c = 7`, `1.110 ± 0.028` stat at `c = 3`, with positive `dRi`). **However, we explicitly withdraw our earlier statement that the `guide = 2.0` partition tends to near-equipartition (`1.04–1.11`):** as documented in Sections 5.1–5.2, fixed-`dx = 0.125` estimators span `1.01–1.26` (`c = 3`) and `0.95–1.51` (`c = 7`), and the single-seed `dx = 0.0625, ppc = 16` controls give `1.32` (`c = 3`) and `5.12` (`c = 7`), showing that `guide = 2.0` `ki/ke` is **not** converged in `dx` or jointly in `(dx, ppc)`.

---

## 5. Direct Convergence and Mechanism Controls (`data/controls.json.gz`, 118 Full Runs)

### 5.1 Direct `ppc = 16, 32, 64, 128` Convergence and `pert = 0` Baseline (Patched `solve_fixed`, `t = 133.32`)

| Case | Run | `dEb` | `dEe` | `dEtot` | `dEtot/|dEb|` | `dEk_i` | `dEk_e` | `ki/ke` | `dRi` | `dRe` | `dTe` |
|---:|:---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `c=0` | `fix_p16` | -3.81e-4 | +2.48e-5 | +8.50e-5 | 22.3% | +2.20e-4 | +2.21e-4 | 1.00 | +1.73e-4 | +1.62e-4 | +3.63e-5 |
| `c=0` | `fix_p32` | -3.59e-4 | +1.17e-5 | +4.51e-5 | 12.5% | +2.05e-4 | +1.87e-4 | 1.10 | +1.90e-4 | +1.56e-4 | +3.65e-5 |
| `c=0` | `fix_p64` | -3.57e-4 | +6.60e-6 | +2.15e-5 | 6.0% | +2.02e-4 | +1.70e-4 | 1.19 | +2.02e-4 | +1.53e-4 | +3.12e-5 |
| `c=0` | `fix_p128` | -3.51e-4 | +3.31e-6 | +1.07e-5 | 3.0% | +1.97e-4 | +1.61e-4 | **1.22** | +2.06e-4 | +1.51e-4 | +3.07e-5 |
| `c=0` | `p0_p32` | -4.18e-5 | +1.20e-5 | +4.17e-5 | 99.7% | +2.19e-5 | +4.95e-5 | 0.44 | +5.23e-6 | +1.80e-5 | +2.89e-6 |
| `c=3` | `fix_p16` | -5.56e-5 | +3.32e-5 | +1.31e-4 | 236.5% | +3.65e-5 | +1.17e-4 | **0.31** | -4.29e-5 | +4.83e-5 | -4.69e-6 |
| `c=3` | `fix_p32` | -6.29e-5 | +1.71e-5 | +6.81e-5 | 108.3% | +3.69e-5 | +7.70e-5 | **0.48** | -1.12e-5 | +3.65e-5 | -3.02e-6 |
| `c=3` | `fix_p64` | -6.87e-5 | +9.35e-6 | +3.35e-5 | 48.7% | +3.81e-5 | +5.47e-5 | **0.70** | +4.44e-6 | +2.86e-5 | -2.28e-6 |
| `c=3` | `fix_p128` | -7.04e-5 | +5.25e-6 | +1.73e-5 | 24.6% | +3.83e-5 | +4.43e-5 | **0.86** | +1.32e-5 | +2.51e-5 | -7.61e-7 |
| `c=3` | `p0_p32` | +3.27e-6 | +1.57e-5 | +6.40e-5 | — | -2.49e-6 | +4.75e-5 | -0.05 | -2.50e-5 | +1.70e-5 | -4.78e-6 |
| `c=4` | `fix_p16` | -2.62e-4 | +3.63e-5 | +8.08e-5 | 30.9% | +1.70e-4 | +1.36e-4 | 1.25 | +7.56e-5 | +3.52e-5 | +8.54e-5 |
| `c=4` | `fix_p32` | -2.44e-4 | +1.78e-5 | +4.10e-5 | 16.8% | +1.53e-4 | +1.14e-4 | 1.34 | +1.17e-4 | +6.45e-5 | +7.29e-5 |
| `c=4` | `fix_p64` | -2.36e-4 | +8.76e-6 | +2.05e-5 | 8.7% | +1.47e-4 | +1.01e-4 | 1.45 | +1.41e-4 | +7.61e-5 | +5.48e-5 |
| `c=4` | `fix_p128` | -2.33e-4 | +4.49e-6 | +9.92e-6 | 4.2% | +1.41e-4 | +9.82e-5 | **1.43** | +1.50e-4 | +8.41e-5 | +4.37e-5 |
| `c=4` | `p0_p32` | -4.40e-5 | +1.74e-5 | +3.95e-5 | 89.7% | +2.57e-5 | +4.03e-5 | 0.64 | -1.17e-5 | -1.18e-5 | +3.61e-5 |
| `c=7` | `fix_p16` | -3.91e-5 | +5.04e-5 | +1.23e-4 | 315.6% | +2.93e-5 | +8.29e-5 | **0.354** | -9.55e-5 | -2.35e-5 | +1.99e-5 |
| `c=7` | `fix_p32` | -5.14e-5 | +2.58e-5 | +6.29e-5 | 122.2% | +3.05e-5 | +5.81e-5 | **0.524** | -3.78e-5 | -3.34e-7 | +1.06e-5 |
| `c=7` | `fix_p64` | -6.23e-5 | +1.33e-5 | +3.29e-5 | 52.8% | +3.70e-5 | +4.50e-5 | **0.822** | -3.11e-6 | +9.07e-6 | +7.01e-6 |
| `c=7` | `fix_p128` | -6.47e-5 | +7.14e-6 | +1.62e-5 | 25.0% | +3.70e-5 | +3.68e-5 | **1.003** | +1.20e-5 | +1.32e-5 | +4.26e-6 |
| `c=7` | `p0_p32` | +1.08e-5 | +2.34e-5 | +5.91e-5 | — | -8.89e-6 | +3.38e-5 | -0.26 | -5.30e-5 | -1.59e-5 | +7.61e-6 |

At `c = 7`, `p0_p32` accounts for **94%** of `dEtot` (`5.91e-5` of `6.29e-5`), **91%** of `dEe`, and **72%** of `dTe`; at `c = 4`, `p0` accounts for **50%** of `dTe` at `ppc = 32` (`3.61e-5` of `7.29e-5`) and **40%** at `ppc = 64`.

**Critical revision — estimator spread and why `fix_p128_c7 = 1.003` does not confirm `1.044`:** Evaluating the archive linear-in-`1/ppc` fit (`2 X₃₂ − X₁₆` extrapolated to `ppc = 128`, i.e., `1.75 X₃₂ − 0.75 X₁₆` on `dEk_i` and `dEk_e`) predicts **`0.864`** at `ppc = 128` for `c = 7`, which lies `0.139` **below** the single-seed patched control `fix_p128_c7 = 1.003` (comparing finite-`ppc = 128` `1.003` directly against the `ppc → ∞` limit `1.044` conflates finite `ppc` with `ppc → ∞`). The table below contrasts statistical-only archive SEs against the full estimator spread at fixed `dx = 0.125` and the single-seed `dx = 0.0625, ppc = 16` controls (`revision1_systematics` in `summary.json`):

| Case | Archive extrap (`± stat SE`) | Arch. fit at `ppc=128` | `fix_p128` (1 seed) | Ctrl `(16,32)` | Ctrl `(32,64)` | Ctrl `(64,128)` | Ctrl OLS `16..128` | `fix−p0` at `ppc=128` | Sys. range (`dx=0.125`) | `dx0625_p16` (1 seed) | Range incl. `dx0625` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `c=0` | `1.272 ± 0.015` | `1.239` | `1.224` | `1.242` | `1.309` | `1.259` | `1.273` | `1.305` | **`1.24–1.31`** | `1.254` | `1.24–1.31` |
| `c=3` | `1.110 ± 0.028` | `0.857` | `0.865` | `1.013` | `1.208` | **`1.139`** | `1.124` | **`1.265`** | **`1.01–1.26`** | **`1.318`** | **`1.01–1.32`** |
| `c=4` | `1.469 ± 0.024` | `1.434` | `1.432` | `1.476` | `1.592` | `1.412` | `1.500` | `1.622` | **`1.41–1.62`** | `1.515` | `1.41–1.62` |
| `c=7` | `1.044 ± 0.037` | **`0.864`** | **`1.003`** | `0.947` | `1.367` | **`1.286`** | `1.209` | **`1.509`** | **`0.95–1.51`** | **`5.117`** | **`0.95–5.12`** |

(Here `Sys. range (dx=0.125)` is the min–max over the six asymptotic/background-subtracted estimators: archive Richardson, control `(16,32)`, `(32,64)`, `(64,128)`, 4-point OLS, and `fix − p0` at `ppc = 128`.) At `guide = 0` (`c = 0, 4`), all estimators agree within `~0.07–0.21`. At `guide = 2.0`, by contrast, the systematic spread at fixed `dx = 0.125` alone is **`0.25`** (`c = 3`, `~9×` the `±0.028` stat SE) and **`0.56`** (`c = 7`, `~15×` the `±0.037` stat SE) — with `fix − p0` over `ppc = 32..128` yielding `1.26–1.35` (`c = 3`) and `1.50–1.62` (`c = 7`) — and expands to **`0.95–5.12`** at `c = 7` once `dx0625_p16_c7` is included.

### 5.2 Grid (`dx`), Timestep (`dt`), Mass-Ratio (`mi/me`), and Horizon (`t = 333.32`) Controls

- **Spatial resolution (`dx ∈ {0.25, 0.125, 0.0625}`):** Halving `dx` from `0.125` to `0.0625` at fixed `ppc = 16` (`256 × 128`, `dt = 0.02`, `t_end = 133.34`, single realization) cuts `dEtot` by **`4.18×`** (`c = 0`: `8.50e-5 → 2.04e-5`, `5.3%` of `|dEb|`), **`4.30×`** (`c = 4`: `8.08e-5 → 1.88e-5`, `7.2%`), **`7.19×`** (`c = 3`: `1.31e-4 → 1.83e-5`, `26.3%`), and **`7.33×`** (`c = 7`: `1.23e-4 → 1.68e-5`, `30.1%`). The extra `+52–63%` `guide = 2.0` `dEtot` spike present at `dx = 0.125` (`Ω_ce/ω_pe = 1.34`) vanishes at `dx = 0.0625`. **However, `ki/ke` is NOT converged in `dx` (or jointly in `dx` and `ppc`):**

| Run (`dx=0.0625, dt=0.02, ppc=16`) | `dEb` | `dEe` (`/|dEb|`) | `dEtot` (`/|dEb|`) | `dEk_i` | `dEk_e` | `ki/ke` | `dBi` | `dBe` | `dRi` | `dRe` |
|:---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `dx0625_p16_c0` | -3.82e-4 | +1.10e-5 (2.9%) | +2.04e-5 (5.3%) | +2.18e-4 | +1.74e-4 | **1.25** | +4.79e-5 | +5.43e-5 | +1.70e-4 | +1.19e-4 |
| `dx0625_p16_c3` | -6.94e-5 | +1.91e-5 (27.5%) | +1.83e-5 (26.3%) | +3.90e-5 | +2.96e-5 | **1.32** | +7.95e-5 | +6.43e-5 | -4.05e-5 | -3.47e-5 |
| `dx0625_p16_c4` | -2.61e-4 | +1.74e-5 (6.7%) | +1.88e-5 (7.2%) | +1.58e-4 | +1.04e-4 | **1.52** | +9.35e-5 | +9.53e-5 | +6.43e-5 | +8.90e-6 |
| `dx0625_p16_c7` | -5.60e-5 | +3.26e-5 (**58.2%**) | +1.68e-5 (30.1%) | +3.37e-5 | +6.58e-6 | **5.12** | +1.27e-4 | +1.05e-4 | -9.34e-5 | -9.81e-5 |
| `dx0625_p0_c0` | -6.10e-5 | +1.03e-5 (16.9%) | +1.91e-5 (31.3%) | +3.33e-5 | +3.66e-5 | 0.91 | +4.45e-5 | +5.48e-5 | -1.12e-5 | -1.82e-5 |
| `dx0625_p0_c3` | +6.54e-7 | +1.75e-5 (—) | +1.81e-5 (—) | -7.18e-6 | +7.19e-6 | -1.00 | +5.04e-5 | +5.39e-5 | -5.76e-5 | -4.67e-5 |

At `dx = 0.0625, ppc = 16`, both `guide = 2.0` runs retain large `dEe` (`27.5%` at `c = 3`, **`58.2%`** at `c = 7`) and pair-cancellation bulk jumps (`dBi, dBe` exceeding `|dEb|`), leaving both `dRi` and `dRe` negative; in `dx0625_p16_c7`, `dEk_e` shrinks to `+6.58e-6`, driving **`ki/ke = 5.12`** (next to `dx0625_p16_c3` at **`1.32`**, and `dx0625 (p16 − p0)` gives `2.06` at `c = 3`). Coarsening to `dx = 0.25, ppc = 32` raises `c = 0` `dEtot` to `1.99e-4` (`55.5%` of `|dEb|`) and shifts `guide = 2.0` `ki/ke` to `0.68` (`c = 3`) and `0.63` (`c = 7`). Thus the continuum `guide = 2.0` `ki/ke` cannot be inferred from these data without joint `(dx, ppc)` multi-seed runs.
- **Timestep (`dt = 0.04 → 0.02`):** `dEtot` is invariant (`c = 0`: `4.51e-5 → 4.35e-5`; `c = 3`: `6.81e-5 → 6.80e-5`; `c = 4`: `4.10e-5 → 3.99e-5`; `c = 7`: `6.29e-5 → 6.31e-5`), ruling out Boris timestep instability.
- **Mass ratio (`mi/me ∈ {4, 25, 100}` at `dt = 0.04, 0.04, 0.02`):** At `guide = 0`, `ki/ke` increases modestly with mass ratio (`c = 0`: `1.134 → 1.097 → 1.297`; `c = 4`: `1.317 → 1.340 → 1.566`), consistent with weak `mi/me` sensitivity in low-`β` heating studies (Shay et al. 2014). At `guide = 2.0`, `dEtot` peaks at `mi/me = 25` (`6.81e-5` / `6.29e-5`) and drops at both `mi/me = 4` (`3.07e-5` / `2.76e-5`) and `mi/me = 100` (`3.35e-5` / `4.05e-5`).
- **Long horizon (`t = 333.32 = 40 Ω_ci⁻¹`, `ppc = 32`):** Reconnection remains sub-fast (`rmax/B0² = 0.0093–0.0326`), though `c = 1` (`g = 0.3, β = 0.04`) reaches `dF = +0.0766` (`40.8%` of upstream flux) with an `m = 2` harmonic `By_m2 = 0.088` missed by `flux_range` alone. Exact parallel electron work `work_epar_e` grows monotonically with guide field (`c = 0..3`: `-1.44e-5 → +2.00e-5 → +4.88e-5 → +6.15e-5`; `c = 4..7`: `-4.32e-7 → +1.16e-5 → +3.57e-5 → +5.11e-5`), while `dEtot` continues growing linearly to `190–196%` of `|dEb|` at `c = 3, 7`.

---

## 6. Spectral Fits and Literature Comparison

### 6.1 Maxwell-Boltzmann vs Power-Law Fits (`E ≥ 0.006`, `h ≥ 1e-6`)

Across all **16/16** archive species-regime spectra (`ppc = 32`, `t = 133.32`), spanning `0.37–0.63` decades up to `2.738e-2 = 3.80 B0²/2`, 3D Maxwell-Boltzmann fits (`ln(h/E^{3/2}) = a − E/T`) outperform power-law fits (`ln(h/E) = a − p ln E`) in **every single case**:
- Maxwell-Boltzmann **`R² = 0.99624 – 0.99999`** (with `T_eff = 8.66e-4 – 1.94e-3`),
- Power-law **`R² = 0.95236 – 0.98657`** (steep `p = 6.86 – 11.32`).

Even at `t = 333.32` (`long_fix_c0..c7`, 15 fitted spectra; `c = 3` electrons have `< 4` bins above `1e-6`), Maxwell-Boltzmann fits remain superior (`R² = 0.98878 – 0.99984` vs power-law `R² = 0.93904 – 0.99037`, `p = 6.08 – 8.79`). Thus no genuine nonthermal power-law tail forms in any `PC-4850` run.

### 6.2 Context Against Verified Literature

- **Reconnection rate:** Peak `dF/dt` in the archive (`0.0116–0.0221 B_{x,asym}²`, `0.0093–0.0326 B0²` at `t = 333.32`) is `3–8×` below the steady-state collisionless rate `~0.1` (Birn et al. 2001; Liu et al. 2017, 2022), placing all runs in an early transient / small-box regime.
- **Species bulk heating partition:** Magnetopause observations and PIC scaling laws report `ΔT_e ≈ 0.017 m_i v_A²` (Phan et al. 2013; Shay et al. 2014, scaling as `(m_i/m_e)^{-0.13}`) and `ΔT_i ≈ 0.13 m_i v_A²` (Phan et al. 2014; Haggerty et al. 2015), i.e., strong ion dominance (`ΔT_i/ΔT_e ~ 5–8`). Here, `ppc → ∞` archive values give `Ri/Re = 0.90–1.83` (`ki/ke = 1.04–1.64`), strongly reflecting the un-reconnected hot Harris sheet (`β_lobe,rec = 0.126–0.516`), early `t = 16 Ω_ci⁻¹` horizon, periodic zero Poynting inflow, and small `16 × 8 d_i` box where exhaust enthalpy equilibrium is not established.
- **Guide-field suppression of acceleration, anti-parallel relativistic comparison, & 3D transport:** Strong guide fields suppress nonthermal electron acceleration in 2D macroscale reconnection (Arnold et al. 2021), consistent with our monotonic drop in `dTe` and `|dEb|` from `g = 0` to `g = 2.0`. By contrast, Werner et al. (2018) explicitly restrict their relativistic electron-proton reconnection study to the **anti-parallel case without a guide field (`B_z = 0`)**, providing magnetization-scaling context rather than guide-field suppression. Moreover, 3D field-line chaos and electron transport (Dahlin et al. 2017; Li et al. 2019), low-`β` laboratory regimes (Ji et al. 2024, arXiv:2410.02138), and near-Sun Parker Solar Probe energy-flux budgets (Eastwood et al. 2026) are entirely outside the 2D `nz = 1`, `dx = 0.125`, symmetric double Harris-sheet model.

---

## 7. Explicit Scope Limits (What Remains Open in `PC-004850`)

1. No inflow density or magnetic-field asymmetry (symmetric Harris sheets only).
2. No 3D geometry (`nz = 1`), suppressing oblique tearing, kink, and 3D particle transport.
3. Unphysical mass ratio (`mi/me = 25` in archive; controls up to `100` only) and `dx/λ_De = 10.42` at `beta = 0.04`.
4. Small periodic double-sheet box (`16 × 8 d_i`, zero net Poynting inflow, inflated `β_lobe,rec = 0.1261 / 0.5159`).
5. Non-charge-conserving CIC + Gauss projection (`O(1/ppc)` self-heating and thermal bulk shot noise), and lack of joint `(dx, ppc)` multi-seed convergence at `guide = 2.0` (`dx0625_p16_c3` gives `ki/ke = 1.32`, `dx0625_p16_c7` gives `5.12`, with negative `dRi, dRe` and `dEe/|dEb| = 27.5%–58.2%`).
6. No genuine nonthermal power-law tail forms (all spectra remain heated Maxwellians spanning `≤ 0.63` decades).

---

## 8. Verified References

- H. Ji, J. Yoo, W. Fox, M. Yamada et al., *Laboratory Study of Collisionless Magnetic Reconnection*, Space Sci. Rev. 219, 76 (2023), https://arxiv.org/abs/2307.07109
- R. Nakamura, J. L. Burch, J. Birn et al., *Outstanding questions and future research of magnetic reconnection*, Space Sci. Rev. (2025), https://arxiv.org/abs/2407.09670
- H. Ji, L. Gao, G. Pomraning, K. Sakai, F. Guo et al., *Study of magnetic reconnection at low-β using laser-powered capacitor coils*, Phys. Plasmas (2024), https://arxiv.org/abs/2410.02138
- J. P. Eastwood, T. D. Phan, J. F. Drake, M. A. Shay, M. Øieroset et al., *Magnetic Reconnection Energy Fluxes in the Near-Sun Heliospheric Current Sheet as Observed by Parker Solar Probe*, ApJ 996, 140 (2026), https://doi.org/10.3847/1538-4357/ae1fe1
- C. C. Haggerty, M. A. Shay, J. F. Drake, T. D. Phan, and C. T. McHugh, *The competition of electron and ion heating during magnetic reconnection*, Geophys. Res. Lett. 42, 9657–9665 (2015), https://doi.org/10.1002/2015GL065961 (https://arxiv.org/abs/1504.02110)
- M. A. Shay, C. C. Haggerty, T. D. Phan, J. F. Drake, P. A. Cassak, P. Wu, M. Øieroset, M. Swisdak, and K. Malakit, *Electron heating during magnetic reconnection: A simulation scaling study*, Phys. Plasmas 21, 122902 (2014), https://doi.org/10.1063/1.4904203 (https://arxiv.org/abs/1410.1206)
- T. D. Phan, M. A. Shay, J. T. Gosling, M. Fujimoto, J. F. Drake, G. Paschmann, M. Øieroset, J. P. Eastwood, and V. Angelopoulos, *Electron bulk heating in magnetic reconnection at Earth's magnetopause: Dependence on the inflow Alfvén speed and magnetic shear*, Geophys. Res. Lett. 40, 4475–4480 (2013), https://doi.org/10.1002/grl.50917
- T. D. Phan, J. F. Drake, M. A. Shay, J. T. Gosling, G. Paschmann, J. P. Eastwood, M. Øieroset, M. Fujimoto, and V. Angelopoulos, *Ion bulk heating in magnetic reconnection exhausts at Earth's magnetopause: Dependence on the inflow Alfvén speed and magnetic shear angle*, Geophys. Res. Lett. 41, 7002–7010 (2014), https://doi.org/10.1002/2014GL061547
- Y.-H. Liu, M. Hesse, F. Guo, W. Daughton, H. Li, P. A. Cassak, and M. A. Shay, *Why does steady-state magnetic reconnection have a maximum local rate of order 0.1?*, Phys. Rev. Lett. 118, 085101 (2017), https://doi.org/10.1103/PhysRevLett.118.085101 (https://arxiv.org/abs/1611.07859)
- Y.-H. Liu, P. A. Cassak, X. Li, M. Hesse, S.-C. Lin, and K. J. Genestreti, *First-Principles Theory of the Rate of Magnetic Reconnection in Magnetospheric and Solar Plasmas*, Commun. Phys. 5, 97 (2022), https://doi.org/10.1038/s42005-022-00854-x (https://arxiv.org/abs/2203.14268)
- J. Birn, J. F. Drake, M. A. Shay, B. N. Rogers, R. E. Denton, M. Hesse, M. Kuznetsova, Z. W. Ma, A. Bhattacharjee, A. Otto, and P. L. Pritchett, *Geospace Environmental Modeling (GEM) magnetic reconnection challenge*, J. Geophys. Res. 106, 3715–3720 (2001), https://doi.org/10.1029/1999JA900449
- G. R. Werner, D. A. Uzdensky, M. C. Begelman, B. Cerutti, and K. Nalewajko, *Non-thermal particle acceleration in collisionless relativistic electron-proton reconnection*, MNRAS 473, 4840–4861 (2018), https://doi.org/10.1093/mnras/stx2530 (https://arxiv.org/abs/1612.04493)
- J. T. Dahlin, J. F. Drake, and M. Swisdak, *The role of three-dimensional transport in driving enhanced electron acceleration during magnetic reconnection*, Phys. Plasmas 24, 092110 (2017), https://doi.org/10.1063/1.4986211 (https://arxiv.org/abs/1706.00481)
- H. Arnold, J. F. Drake, M. Swisdak, F. Guo, J. T. Dahlin, B. Chen, G. Fleishman, L. Glesener, E. Kontar, T. Phan, and C. Shen, *Electron Acceleration during Macroscale Magnetic Reconnection*, Phys. Rev. Lett. 126, 135101 (2021), https://doi.org/10.1103/PhysRevLett.126.135101 (https://arxiv.org/abs/2011.01147)
- X. Li, F. Guo, H. Li, A. Stanier, and P. Kilian, *Formation of Power-law Electron Energy Spectra in Three-dimensional Low-β Magnetic Reconnection*, ApJ 884, 118 (2019), https://doi.org/10.3847/1538-4357/ab4256 (https://arxiv.org/abs/1909.01911)

# PC-004850: Energy Partition in Single-X-Line Collisionless Reconnection — Deep Audit, Solver Patches, and Convergence Suite

Partial, machine-verified audit, bug diagnosis, patched-solver verification, and convergence-control contribution to Physics Commons problem **`PC-004850`** (*Energy partition in single-X-line collisionless magnetic reconnection*).

## Headline Findings

1. **Shared solver lineage disclosed:** `data/solve.cpp.gz` (`10,803` bytes raw, `md5 = 09cf10e29988011193c770e57b33f8a9`) is byte-identical to the shared spectral-Maxwell PIC baseline in `PC-8963` (`#7317`), `PC-755` (`#7336`), `PC-4227` (`#7345`), and `PC-3172` (`#7366`).
2. **Complete 512-run archive verified (`data/results_0.json.gz`–`data/results_3.json.gz`):** 4 shards, **512/512 complete**, `failed = 0`, 16,896 snapshots, 8 regimes (`guide ∈ {0.0, 0.3, 1.0, 2.0}` × `beta ∈ {0.04, 0.40}`, `Ti/Te = 1`, `mi/me = 25`, `128 × 64 × 1`, `dx = 0.125`, `dt = 0.04`, `B0 = 0.12`, `t_end = 133.32 = 16 Ω_ci⁻¹`) × 2 particle counts (`ppc ∈ {16, 32}`) × 32 realizations. Machine-verified invariants: `max_gauss = 1.7482e-18`, `max_divB = 5.2133e-18`, `max_etot_resid = 1.0240e-10`, `max_rand_resid = 1.0000e-11`, `max_spec_drift = 4.3591e-08`, `max_dP = 1.8663e-05`, `max_flux0_err = 1.0361e-11`.
3. **Six diagnosed defects and verified patches (`data/solve_fixed.cpp.gz`, `data/controls.json.gz`):**
   - **Silent 2D `1.15×` perturbation boost:** `e = 1 + 0.15 cos(z)` evaluates to `1.15` at `nz = 1`, matching all 512 archive `flux_range(0)` values (`0.0558773507`) to `1.04e-11` vs `0.0485890006` for the recorded `pert = 0.08`. Fixing `e = 1` reduces `t = 133.32` `|dEb|` by `14–18%` across all 8 regimes.
   - **Missing perturbation current `J_pert = curl(δB)` at `t = 0`:** Ampère's law launches an `ω_pe`-timescale burst matching analytic `-0.5 <(curl δB)^2> dt^2 = -9.2853e-08` (observed step-1 `dEe` drop `> 5×`, e.g., `c = 0`: `1.090e-07 → 1.769e-08`, `6.2×`; `t = 0.40` `dEk_e` drops `2.76×` at `c = 0` and `4.59×` at `c = 4`).
   - **Relativistic thermal drift dilution of `J_eq` + `f·sinc²` mismatch:** Non-Jüttner Gaussian-`u` draws dilute `<v_z>/v_drift` to `0.9728` at the sheet center (`mi/me = 25`) and `0.9191` (`mi/me = 100`). Adding `fix_jrel` (exact 1D quadrature `relDriftFactor`) drops `pert = 0` step-1 `dEb` from `-1.767e-07 → -1.039e-07` (`r = 25`, matching the analytic `f·sinc²` floor `-1.015e-07` within `2.4%`) and `-8.146e-08 → -2.823e-08` (`r = 100`, `2.89×` smaller).
   - **Exact pair-cancellation jump in `bulk`/`random`:** Paired opposite thermal draws cancel shot noise at `t = 0` only, generating a spurious `(2/3)<nT_s>/ppc` bulk jump as pairs separate (and matching `dBi(16)−dBi(32)` to `0.99–1.13×`, electrons `0.83–0.96×` due to Debye shielding at `beta = 0.40`). Unpaired controls (`no_pair_cancel = 1`) directly reproduce Richardson `ppc → ∞` `dBi` and `dBe` across all 4 corner regimes (`c = 0, 3, 4, 7`).
   - **Legacy staggered `JdotE` & diagnostic gaps:** Electron `∫ J·E dt` has the **wrong sign in 8/8 cases** (up to `-17.51×` at `c = 6`) and scales as `1/ppc`. `solve_fixed.cpp.gz` implements machine-exact half-kick Boris work (`max_work_err = 1.0000e-11`, `max_epar_eperp_err = 1.0000e-12`), `By` harmonics `m = 1..4`, and `Ez(X) − Ez(O)` (`corr(dF/dt, Ez_sheet_mean)` is negative at `c = 0, 1`).
   - **Non-Jüttner `tail_frame(0)` asymmetry & `Ly = 8 d_i` lobe `beta` inflation** (cross-checked with sibling `PC-3172 #7366`): Gaussian `u` suppresses initial `tail_frame_e(0)` by `40%` relative to ions, and finite `Ly = 8 d_i` inflates midplane reconnecting beta to **`β_lobe,rec = 0.1261`** (`3.15×` nominal `0.04`) and **`0.5159`** (`1.29×` nominal `0.40`).
4. **Strongest physics finding — `guide = 2.0` self-heating artifact reverses apparent species dominance:**
   - Across all 16 archive strata, `dEtot(t)` grows linearly (`R² = 0.99946–0.99996`) and halves cleanly with `ppc` (`1.946–2.012×`). At `guide = 2.0`, `dEtot/|dEb|` reaches **`193.1–244.6%`** (`ppc = 16`) and **`87.8–98.6%`** (`ppc = 32`), flipping `dRi` negative and making electrons appear `2–3×` favored (`dEk_i/dEk_e = 0.312–0.542`).
   - Archive Richardson `1/ppc` extrapolation reverses the spurious electron-favored ratio to `ki/ke = 1.110 ± 0.028` (`c = 3`) and `1.044 ± 0.037` (`c = 7`), where **`± 0.028` and `± 0.037` are statistical sampling SEs only** (fixed `dx = 0.125`, `dt = 0.04`, `ppc ∈ {16, 32}`). **We withdraw the prior near-equipartition claim:** `guide = 2.0` `ki/ke` is not converged in `dx` or jointly in `(dx, ppc)`. Single-seed patched controls give `c = 7`: `0.354 → 0.524 → 0.822 → 1.003` and `c = 3`: `0.311 → 0.479 → 0.695 → 0.865` (`ppc = 16, 32, 64, 128`). The `ppc = 128` value `1.003` at `c = 7` does **not** directly confirm the extrapolated `1.044`: the archive `1/ppc` fit predicts **`0.864`** at `ppc = 128` (`0.857` at `c = 3`), extrapolating the `ppc = 64, 128` controls gives **`1.29`** (`1.14` at `c = 3`), and subtracting `pert = 0` at `ppc = 128` gives **`1.51`** (`1.26` at `c = 3`), yielding fixed-`dx = 0.125` systematic ranges of **`1.01–1.26`** (`c = 3`) and **`0.95–1.51`** (`c = 7`).
   - Zero-perturbation (`pert = 0`) controls account for **`94%`** of `dEtot` at `c = 7` (`ppc = 32`) and `40–70%` of `dTe` at `c = 4` (`beta = 0.40`). Halving grid spacing to `dx = 0.0625` (`256 × 128`, `dt = 0.02`, `ppc = 16`, single realization) drops `dEtot` by `4.18–4.30×` at `guide = 0` and **`7.19–7.33×`** at `guide = 2.0` (eliminating the `+52–63%` `guide = 2.0` `dEtot` spike), whereas halving `dt = 0.02` leaves `dEtot` unchanged. However, at `dx = 0.0625, ppc = 16`, **`dx0625_p16_c3` gives `ki/ke = 1.32`** (`dEe/|dEb| = 27.5%`, `dEtot/|dEb| = 26.3%`) and **`dx0625_p16_c7` gives `ki/ke = 5.12`** (`dEe/|dEb| = 58.2%`, `dEtot/|dEb| = 30.1%`, tiny `dEk_e = +6.58e-6`, both with negative `dRi, dRe`), expanding the `c = 7` spread to **`0.95–5.12`**.
5. **Pre-fast reconnection & absence of nonthermal power laws:** Peak `dF/dt` is only `0.0116–0.0221 B_{x,asym}²` (`3.5–8.4%` of upstream flux reconnected by `t = 133.32`), and **16/16** archive species spectra at `t = 133.32` are well fit by heated Maxwell-Boltzmann distributions (`R² = 0.99624–0.99999` vs power-law `R² = 0.95236–0.98657`, `p = 6.86–11.32` over `0.37–0.63` decades). At `t = 333.32`, **15/15** fitted spectra (`c = 3` electrons have `< 4` bins above `1e-6`) likewise favor Maxwell-Boltzmann fits (`R² = 0.98878–0.99984` vs power-law `R² = 0.93904–0.99037`, `p = 6.08–8.79` over `0.37–0.63` decades).

Full **`PC-004850`** remains open (missing density/field asymmetry, `mi/me = 1836`, 3D transport, larger periodic/open domains, joint `(dx, ppc)` multi-seed convergence at `guide = 2.0`, and genuine nonthermal tail formation). See [proof.md](proof.md).

## Reproduction

```sh
PYTHONDONTWRITEBYTECODE=1 sh verify.sh
```

Pure Python 3 standard library only; verified byte-identical across two consecutive runs with **17/17 fail-closed tamper tests** rejected (`check_output.txt` SHA-256 `8f3506f5dc06da0213a74c349da2c04cb35d26f064a4cfea3244ddb8bb0fc59d`).

## Contents

- `proof.md` — full technical report, derivations, archive & control tables, spectral fits, scope limits, and verified citations
- `verify.py` / `verify.sh` — pure-stdlib verifier and 17/17 fail-closed tamper suite
- `check_output.txt` — exact stdout of `PYTHONDONTWRITEBYTECODE=1 sh verify.sh`
- `summary.json` — machine-readable archive, extrapolation, spectral-fit, and 118-run control summary
- `log.md` — concise audit and verification log
- `manifest.json` — SHA-256 and byte sizes of all tracked files
- `data/` — `gzip -9 -n` compressed `problem.json.gz`, `results_0.json.gz`–`results_3.json.gz`, `solve.cpp.gz`, `solve_fixed.cpp.gz`, `controls.json.gz` (118 full + 41 early + parity + unit tests), and `data/manifest.json` (`10,764,730` bytes gz / `34,266,190` bytes raw)

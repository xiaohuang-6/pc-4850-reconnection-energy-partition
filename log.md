# Audit and Verification Log — PC-004850

- **Duplicate check:** Confirmed zero open/accepted `PC-4850` issues on `OpenRSI-Foundation/physics-commons` before publishing (references appear only in shared-solver disclosures of `#7336` and `#7345`).
- **Shared solver check:** Verified `solve.cpp` raw size `10,803` bytes, `md5 = 09cf10e29988011193c770e57b33f8a9`, identical to `PC-8963` (`#7317`), `PC-755` (`#7336`), `PC-4227` (`#7345`), and `PC-3172` (`#7366`).
- **Archive audit:** Verified 4/4 shards (`512/512` complete, `failed = 0`, `16,896` snapshots), exact `flux_range(0)` matching `e = 1.15`, `max_gauss = 1.7482e-18`, `max_divB = 5.2133e-18`, `max_etot_resid = 1.0240e-10`, `max_rand_resid = 1.0000e-11`, `max_spec_drift = 4.3591e-08`, `max_dP = 1.8663e-05`.
- **Bugs diagnosed & patched (`data/solve_fixed.cpp.gz`):**
  1. `fix_e`: removed unintended `e = 1 + 0.15 cos(0) = 1.15` 2D perturbation boost (`flux_range(0): 0.055877 → 0.048589`).
  2. `fix_jpert`: initialized `J_e,pert = f_pert (curl δB)_z`, cutting step-1 `dEe(0.04)` by `5.3–6.2×` (matching analytic `-9.2853e-08`).
  3. `fix_jrel`: compensated relativistic Gaussian-`u` thermal drift dilution via 1D quadrature `relDriftFactor`, dropping `pert = 0` step-1 `dEb(0.04)` to the analytic `f·sinc²` floor (`-1.039e-07` vs `-1.015e-07` at `r = 25`; `2.89–3.43×` reduction at `r = 100`).
  4. `no_pair_cancel`: confirmed opposite-pair thermal cancellation causes the `t = 0 → 1` bulk jump and directly reproduced Richardson `ppc → ∞` `dBi`/`dBe` at `t = 133.32`.
  5. Exact half-kick Boris work (`work_exact`, `work_epar`, `work_eperp`), `By` harmonics `m = 1..4`, `Ez(X) − Ez(O)`, and CIC/local-temperature tail diagnostics (`max_work_err = 1.0000e-11`, `max_epar_eperp_err = 1.0000e-12`).
  6. Diagnosed Gaussian-`u` `40%` initial `Te0/Ti0` tail suppression and `Ly = 8 d_i` lobe `beta` inflation (`β_lobe,rec = 0.1261` and `0.5159`), cross-checked with `PC-3172` (`#7366`).
- **Parity check:** `solve_fixed` with flags disabled reproduces `solve.cpp` and the `PC-4850` archive with `0.00e+00` difference on all 18 printed observables at `t = 4.16` (`c = 0, ppc = 32, rep = 1`).
- **Unit tests:** Relativistic Boris `conv_ratio = 3.8946`, `max_dgamma_rel = 2.1171e-16`, `ExB_vx = 0.05000194`, vacuum spectral Maxwell `phase_err = 2.7577e-15`.
- **Control suite:** Executed 118 full-resolution + 41 early-step runs (`ppc ∈ {16, 32, 64, 128}`, `pert = 0`, `dx ∈ {0.25, 0.125, 0.0625}`, `dt ∈ {0.04, 0.02}`, `mi/me ∈ {4, 25, 100}`, `t_end = 333.32`, `orig`/`jp`/`fix`/`jrel`/`nopair`); packaged losslessly in `data/controls.json.gz`.
- **Literature verification:** Confirmed metadata, arXiv IDs, and DOIs of all 15 cited papers via web search.
- **Deterministic verification:** `PYTHONDONTWRITEBYTECODE=1 sh verify.sh` executed twice with byte-identical output (`check_output.txt` SHA-256 `cc220f39999ca9d4384dc15724bc23ecb359a559b192ba4379d006efac79262c`), **15/15** tamper tests rejected.

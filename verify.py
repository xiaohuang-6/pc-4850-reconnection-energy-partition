#!/usr/bin/env python3
"""Pure-stdlib verifier and 17/17 fail-closed tamper suite for PC-004850."""

import copy
import gzip
import hashlib
import json
import math
import sys
from pathlib import Path
from typing import Dict, List, Tuple

ROOT = Path(__file__).resolve().parent
DATA = ROOT / "data"

B0 = 0.12
DX = 0.125
DT = 0.04
NX = 128
NY = 64
DELTA = 0.65
NS = 2.0
PERT = 0.08
MI_ME = 25
KX = 2.0 * math.pi / (NX * DX)
KY = 2.0 * math.pi / (NY * DX)
GUIDES = (0.0, 0.3, 1.0, 2.0)
BETAS = (0.04, 0.40)
EXPECTED_SOLVE_MD5 = "09cf10e29988011193c770e57b33f8a9"

F_PERT = math.exp(-0.5 * DX * DX * (KX * KX + KY * KY))


def flux0_analytic(e_fac: float) -> float:
    flux = 0.0
    lo = 1e50
    hi = -1e50
    for i in range(NX):
        by = B0 * PERT * math.sin(KX * i * DX) * e_fac * F_PERT
        flux -= by * DX
        lo = min(lo, flux)
        hi = max(hi, flux)
    return hi - lo


FLUX0_E1P15 = flux0_analytic(1.15)
FLUX0_E1P00 = flux0_analytic(1.0)
CURL_DB_SQ = 0.25 * (B0 * PERT * 1.15 * (KX + KY * KY / KX) * F_PERT) ** 2
STEP1_PRED_JP = -0.5 * CURL_DB_SQ * DT * DT
PSI_UP = sum(B0 * math.tanh(math.cos(KY * j * DX) / (KY * DELTA)) * DX for j in range(NY // 4))
A_LOBE0 = 1.0 - math.tanh(1.0 / (KY * DELTA)) ** 2
BX_LOBE0_SQ = math.tanh(1.0 / (KY * DELTA)) ** 2


def ms(xs: List[float]) -> Tuple[float, float]:
    n = len(xs)
    m = sum(xs) / n
    v = sum((x - m) ** 2 for x in xs) / (n - 1) if n > 1 else 0.0
    return m, math.sqrt(v / n)


def ols_fit(ts: List[float], ys: List[float]) -> Tuple[float, float, float]:
    mt = sum(ts) / len(ts)
    my = sum(ys) / len(ys)
    sxx = sum((t - mt) ** 2 for t in ts)
    syy = sum((y - my) ** 2 for y in ys)
    sxy = sum((t - mt) * (y - my) for t, y in zip(ts, ys))
    b = sxy / sxx
    a = my - b * mt
    r2 = (sxy * sxy) / (sxx * syy) if sxx * syy > 0 else 0.0
    return b, a, r2


def fit_spec(spec: List[float], emin: float = 0.006, hmin: float = 1e-6) -> dict:
    pts = []
    for k, h in enumerate(spec):
        e = 10.0 ** (-7.0 + (k + 0.5) / 8.0)
        if e >= emin and h >= hmin:
            pts.append((e, h))
    assert len(pts) >= 4, f"too few tail bins: {len(pts)}"
    b_mb, _, r2_mb = ols_fit([e for e, _ in pts], [math.log(h / (e ** 1.5)) for e, h in pts])
    b_pl, _, r2_pl = ols_fit([math.log(e) for e, _ in pts], [math.log(h / e) for e, h in pts])
    return {"n_bins": len(pts), "T_eff": -1.0 / b_mb, "r2_mb": r2_mb, "p": -b_pl, "r2_pl": r2_pl}


def verify_data_manifest(manifest: dict, data_dir: Path) -> Tuple[str, str]:
    assert manifest.get("schema") == "pc-data-manifest-v1", "bad data manifest schema"
    assert manifest.get("problem_id") == "PC-004850", "bad data manifest problem_id"
    expected = {
        "controls.json.gz",
        "problem.json.gz",
        "results_0.json.gz",
        "results_1.json.gz",
        "results_2.json.gz",
        "results_3.json.gz",
        "solve.cpp.gz",
        "solve_fixed.cpp.gz",
    }
    files = manifest["files"]
    assert set(files.keys()) == expected, f"unexpected data files: {set(files.keys())}"
    tot_gz = tot_raw = 0
    solve_md5 = ""
    solve_fixed_sha = ""
    for name in sorted(expected):
        meta = files[name]
        p = data_dir / name
        assert p.is_file(), f"missing {name}"
        gb = p.read_bytes()
        assert len(gb) == meta["gz_bytes"], f"gz_bytes mismatch for {name}"
        assert hashlib.sha256(gb).hexdigest() == meta["gz_sha256"], f"gz_sha256 mismatch for {name}"
        rb = gzip.decompress(gb)
        assert len(rb) == meta["raw_bytes"], f"raw_bytes mismatch for {name}"
        rsha = hashlib.sha256(rb).hexdigest()
        assert rsha == meta["raw_sha256"], f"raw_sha256 mismatch for {name}"
        assert hashlib.md5(rb).hexdigest() == meta["raw_md5"], f"raw_md5 mismatch for {name}"
        tot_gz += len(gb)
        tot_raw += len(rb)
        if name == "solve.cpp.gz":
            solve_md5 = meta["raw_md5"]
            assert solve_md5 == EXPECTED_SOLVE_MD5, f"unexpected solve.cpp md5: {solve_md5}"
        elif name == "solve_fixed.cpp.gz":
            solve_fixed_sha = rsha
            txt = rb.decode("utf-8")
            for tok in ("fix_e", "fix_jpert", "fix_jrel", "relDriftFactor", "work_exact", "work_epar", "work_eperp", "By_harm", "Ez_XO"):
                assert tok in txt, f"missing patch token {tok} in solve_fixed.cpp"
    assert tot_gz == manifest["total_gz_bytes"], "total_gz_bytes mismatch"
    assert tot_raw == manifest["total_raw_bytes"], "total_raw_bytes mismatch"
    return solve_md5, solve_fixed_sha


def check_archive_and_summary(shards: List[dict], controls: dict, summary: dict) -> dict:
    assert len(shards) == 4, "expected 4 shards"
    cases: List[dict] = []
    for idx, sh in enumerate(shards):
        assert sh.get("problem") == "PC-4850", f"bad problem in shard {idx}"
        assert sh.get("task") == idx, f"bad task in shard {idx}"
        assert sh.get("failed") == 0, f"nonzero failed in shard {idx}"
        assert len(sh.get("cases", [])) == 128, f"expected 128 cases in shard {idx}"
        cases.extend(sh["cases"])
    assert len(cases) == 512, f"expected 512 cases, got {len(cases)}"

    seen = set()
    by_key: Dict[Tuple[int, int], List[dict]] = {}
    n_snaps = 0
    max_gauss = 0.0
    max_divB = 0.0
    max_etot_resid = 0.0
    max_rand_resid = 0.0
    max_spec_drift = 0.0
    max_dP = 0.0
    max_flux0_err = 0.0
    n_mean = summary["model"]["analytic_n_mean"]

    for c in cases:
        assert c.get("complete") is True, f"incomplete run case={c.get('case')}"
        cid = c["case"]
        key = (cid, c["seed_pair"], c["ppc"])
        assert key not in seen, f"duplicate run key {key}"
        seen.add(key)
        assert c["grid"] == [NX, NY, 1], "unexpected grid"
        assert math.isclose(c["dx"], DX, abs_tol=1e-12)
        assert math.isclose(c["dt"], DT, abs_tol=1e-12)
        assert c["mi_me"] == MI_ME
        assert math.isclose(c["B0"], B0, abs_tol=1e-12)
        assert math.isclose(c["guide"], GUIDES[cid % 4], abs_tol=1e-12)
        assert math.isclose(c["beta"], BETAS[cid // 4], abs_tol=1e-12)
        assert c["Ti_Te"] == 1
        assert math.isclose(c["perturbation"], PERT, abs_tol=1e-12)

        ser = c["series"]
        assert len(ser) == 33, f"expected 33 snapshots, got {len(ser)}"
        assert ser[0]["t"] == 0.0
        assert math.isclose(ser[-1]["t"], 133.32, abs_tol=1e-6)
        s0 = ser[0]
        f0_err = abs(s0["flux_range"] - FLUX0_E1P15)
        assert f0_err <= 1e-8, f"flux_range(0) e=1.15 mismatch: {f0_err}"
        max_flux0_err = max(max_flux0_err, f0_err)
        ss0 = [sum(s0["species"][sp]["spectrum"]) for sp in (0, 1)]
        for v in ss0:
            assert abs(v - n_mean) <= 1e-3, f"unexpected t=0 spectrum density sum: {v}"

        for s in ser:
            n_snaps += 1
            vals = [s["t"], s["Eb"], s["Ee"], s["gauss"], s["divB"], s["flux_range"], s["Ez_sheet_mean"], s["Etot"], *s["P"]]
            for sp in s["species"]:
                vals.extend([sp["kinetic"], sp["bulk"], sp["random"], sp["tail_frame"], sp["jet_max"], sp["JdotE"]])
                vals.extend(sp["spectrum"])
            for v in vals:
                assert math.isfinite(v), f"non-finite value detected: {v}"
            assert s["gauss"] <= 1e-17, f"gauss violation: {s['gauss']}"
            assert s["divB"] <= 1e-17, f"divB violation: {s['divB']}"
            max_gauss = max(max_gauss, s["gauss"])
            max_divB = max(max_divB, s["divB"])
            et_calc = s["Eb"] + s["Ee"] + s["species"][0]["kinetic"] + s["species"][1]["kinetic"]
            et_res = abs(s["Etot"] - et_calc)
            assert et_res <= 2e-10, f"Etot residual violation: {et_res}"
            max_etot_resid = max(max_etot_resid, et_res)
            for sp_i, sp in enumerate(s["species"]):
                r_res = abs(sp["random"] - (sp["kinetic"] - sp["bulk"]))
                assert r_res <= 1e-10, f"random residual violation: {r_res}"
                max_rand_resid = max(max_rand_resid, r_res)
                assert len(sp["spectrum"]) == 80, "bad spectrum length"
                sd = abs(sum(sp["spectrum"]) - ss0[sp_i])
                assert sd <= 1e-7, f"spectrum drift violation: {sd}"
                max_spec_drift = max(max_spec_drift, sd)
            dP = math.sqrt(sum((s["P"][k] - s0["P"][k]) ** 2 for k in range(3)))
            assert dP <= 2.5e-5, f"momentum drift violation: {dP}"
            max_dP = max(max_dP, dP)
        by_key.setdefault((cid, c["ppc"]), []).append(c)

    assert n_snaps == 16896, f"expected 16896 snapshots, got {n_snaps}"
    inv = summary["invariants"]
    assert inv["total_runs"] == 512 and inv["total_snapshots"] == 16896
    assert math.isclose(inv["max_gauss"], max_gauss, rel_tol=1e-9, abs_tol=1e-22)
    assert math.isclose(inv["max_divB"], max_divB, rel_tol=1e-9, abs_tol=1e-22)
    assert math.isclose(inv["max_etot_resid"], max_etot_resid, rel_tol=1e-9, abs_tol=1e-15)
    assert math.isclose(inv["max_rand_resid"], max_rand_resid, rel_tol=1e-9, abs_tol=1e-15)
    assert math.isclose(inv["max_spec_drift"], max_spec_drift, rel_tol=1e-9, abs_tol=1e-12)
    assert math.isclose(inv["max_dP"], max_dP, rel_tol=1e-9, abs_tol=1e-10)
    assert math.isclose(inv["max_flux0_err"], max_flux0_err, rel_tol=1e-9, abs_tol=1e-12)
    assert math.isclose(summary["model"]["analytic_flux0_e1p15"], FLUX0_E1P15, abs_tol=1e-12)
    assert math.isclose(summary["model"]["analytic_flux0_e1p00"], FLUX0_E1P00, abs_tol=1e-12)
    assert math.isclose(summary["model"]["analytic_step1_dEb_jpert"], STEP1_PRED_JP, rel_tol=1e-9)

    strata_map = {}
    for cid in range(8):
        for ppc in (16, 32):
            runs = by_key[(cid, ppc)]
            assert len(runs) == 32, f"expected 32 runs for c={cid}, ppc={ppc}"
            m_deb, _ = ms([r["series"][-1]["Eb"] - r["series"][0]["Eb"] for r in runs])
            m_dee, _ = ms([r["series"][-1]["Ee"] - r["series"][0]["Ee"] for r in runs])
            m_det, _ = ms([r["series"][-1]["Etot"] - r["series"][0]["Etot"] for r in runs])
            m_dki, _ = ms([r["series"][-1]["species"][0]["kinetic"] - r["series"][0]["species"][0]["kinetic"] for r in runs])
            m_dke, _ = ms([r["series"][-1]["species"][1]["kinetic"] - r["series"][0]["species"][1]["kinetic"] for r in runs])
            m_dbi, _ = ms([r["series"][-1]["species"][0]["bulk"] - r["series"][0]["species"][0]["bulk"] for r in runs])
            m_dbe, _ = ms([r["series"][-1]["species"][1]["bulk"] - r["series"][0]["species"][1]["bulk"] for r in runs])
            m_dri, _ = ms([r["series"][-1]["species"][0]["random"] - r["series"][0]["species"][0]["random"] for r in runs])
            m_dre, _ = ms([r["series"][-1]["species"][1]["random"] - r["series"][0]["species"][1]["random"] for r in runs])
            m_df, _ = ms([r["series"][-1]["flux_range"] - r["series"][0]["flux_range"] for r in runs])
            m_jee, _ = ms([
                sum(0.5 * (r["series"][k]["species"][1]["JdotE"] + r["series"][k + 1]["species"][1]["JdotE"]) * (r["series"][k + 1]["t"] - r["series"][k]["t"]) for k in range(32))
                for r in runs
            ])
            sr = summary["strata"][2 * cid + (0 if ppc == 16 else 1)]
            assert sr["case"] == cid and sr["ppc"] == ppc
            assert math.isclose(sr["dEb_mean"], m_deb, rel_tol=1e-9, abs_tol=1e-12)
            assert math.isclose(sr["dEe_mean"], m_dee, rel_tol=1e-9, abs_tol=1e-12)
            assert math.isclose(sr["dEtot_mean"], m_det, rel_tol=1e-9, abs_tol=1e-12)
            assert math.isclose(sr["dEk_i_mean"], m_dki, rel_tol=1e-9, abs_tol=1e-12)
            assert math.isclose(sr["dEk_e_mean"], m_dke, rel_tol=1e-9, abs_tol=1e-12)
            assert math.isclose(sr["dBulk_i_mean"], m_dbi, rel_tol=1e-9, abs_tol=1e-12)
            assert math.isclose(sr["dBulk_e_mean"], m_dbe, rel_tol=1e-9, abs_tol=1e-12)
            assert math.isclose(sr["dRand_i_mean"], m_dri, rel_tol=1e-9, abs_tol=1e-12)
            assert math.isclose(sr["dRand_e_mean"], m_dre, rel_tol=1e-9, abs_tol=1e-12)
            assert math.isclose(sr["ki_over_ke"], m_dki / m_dke, rel_tol=1e-9, abs_tol=1e-12), f"ki/ke mismatch c={cid} ppc={ppc}"
            assert math.isclose(sr["dF_mean"], m_df, rel_tol=1e-9, abs_tol=1e-12)
            assert math.isclose(sr["int_JdotE_e"], m_jee, rel_tol=1e-9, abs_tol=1e-12)
            assert sr["dEtot_r2"] > 0.999, f"dEtot linearity unexpectedly low: {sr['dEtot_r2']}"
            strata_map[(cid, ppc)] = (m_deb, m_dki, m_dke, m_det)
            if ppc == 32:
                for sp_i in (0, 1):
                    spec_m = [sum(r["series"][-1]["species"][sp_i]["spectrum"][k] for r in runs) / 32.0 for k in range(80)]
                    sf = fit_spec(spec_m, 0.006, 1e-6)
                    assert sf["r2_mb"] > 0.995, f"Maxwellian fit unexpectedly low: c={cid} sp={sp_i}"
                    assert sf["r2_mb"] > sf["r2_pl"], f"power-law beat Maxwellian: c={cid} sp={sp_i}"

    for cid in range(8):
        ex = summary["extrapolations"][cid]
        deb16, i16, e16, t16 = strata_map[(cid, 16)]
        deb32, i32, e32, t32 = strata_map[(cid, 32)]
        ki0 = 2.0 * i32 - i16
        ke0 = 2.0 * e32 - e16
        assert math.isclose(ex["ki_over_ke_extrap_0"], ki0 / ke0, rel_tol=1e-9, abs_tol=1e-12)
        assert math.isclose(ex["dEtot_ratio_16_32"], t16 / t32, rel_tol=1e-9, abs_tol=1e-12)
        assert 1.90 < ex["dEtot_ratio_16_32"] < 2.05
        b_nom = BETAS[cid // 4]
        assert math.isclose(ex["beta_lobe_rec"], (b_nom + A_LOBE0) / BX_LOBE0_SQ, rel_tol=1e-9)

    # Verify controls bundle (118 full + 41 early + parity + unit tests)
    assert controls.get("schema") == "pc-4850-controls-v1"
    ut = controls["unit_tests"]
    assert ut["boris_max_dgamma_rel"] < 1e-14
    assert 3.8 < ut["boris_conv_ratio"] < 4.1
    assert abs(ut["ExB_vx"] - ut["ExB_vx_target"]) < 1e-5
    assert ut["vacuum_maxwell_phase_err_t10"] < 1e-14

    full = controls["full_runs"]
    assert len(full) == 118, f"expected 118 full control runs, got {len(full)}"
    c_max_g = c_max_d = c_max_we = c_max_epe = 0.0
    for name, d in full.items():
        assert d["complete"] is True, f"incomplete control {name}"
        s0 = d["series"][0]
        for s in d["series"]:
            assert s["gauss"] <= 1e-17 and s["divB"] <= 1e-17, f"control field bound fail {name}"
            c_max_g = max(c_max_g, s["gauss"])
            c_max_d = max(c_max_d, s["divB"])
            for sp in (0, 1):
                dk = s["species"][sp]["kinetic"] - s0["species"][sp]["kinetic"]
                we = s["species"][sp]["work_exact"]
                err_w = abs(dk - we)
                err_ep = abs(s["species"][sp]["work_epar"] + s["species"][sp]["work_eperp"] - we)
                assert err_w <= 2e-11, f"work_exact mismatch {name}: {err_w}"
                assert err_ep <= 2e-12, f"epar+eperp mismatch {name}: {err_ep}"
                c_max_we = max(c_max_we, err_w)
                c_max_epe = max(c_max_epe, err_ep)
    cs = summary["controls_summary"]
    assert cs["n_full_runs"] == 118 and cs["n_early_runs"] == len(controls["early_ablations"]) == 41
    assert math.isclose(cs["max_gauss"], c_max_g, rel_tol=1e-9, abs_tol=1e-22)
    assert math.isclose(cs["max_divB"], c_max_d, rel_tol=1e-9, abs_tol=1e-22)
    assert math.isclose(cs["max_work_err"], c_max_we, rel_tol=1e-9, abs_tol=1e-15)
    assert math.isclose(cs["max_epar_eperp_err"], c_max_epe, rel_tol=1e-9, abs_tol=1e-15)

    # Check step-1 J_pert fix reduction matches analytic prediction across all 8 cases
    early = controls["early_ablations"]
    for cid in range(8):
        eo = early[f"early_orig_c{cid}"]
        ej = early[f"early_jp_c{cid}"]
        ef = early[f"early_fix_c{cid}"]
        assert math.isclose(eo["series"][0]["flux_range"], FLUX0_E1P15, abs_tol=1e-8)
        assert math.isclose(ef["series"][0]["flux_range"], FLUX0_E1P00, abs_tol=1e-8)
        dee_orig = eo["series"][1]["Ee"] - eo["series"][0]["Ee"]
        dee_jp = ej["series"][1]["Ee"] - ej["series"][0]["Ee"]
        assert dee_orig / dee_jp > 5.0, f"expected >5x step-1 dEe drop for c={cid}"

    # Check parity between solve_orig and solve_fixed(all=0) at t=4.16
    par = controls["parity_t4p16_c0_rep1"]
    for k in ("Eb", "Ee", "flux_range", "Ez_sheet_mean", "Etot"):
        assert par["orig_t1"][k] == par["fix0_t1"][k], f"parity mismatch on {k}"

    # Check ppc=16..128 progression on c=7 (finite ppc=128 is NOT converged in dx; dx0625_p16_c7 gives 5.117)
    kikes_c7 = [
        (full[f"fix_p{p}_c7"]["series"][-1]["species"][0]["kinetic"] - full[f"fix_p{p}_c7"]["series"][0]["species"][0]["kinetic"])
        / (full[f"fix_p{p}_c7"]["series"][-1]["species"][1]["kinetic"] - full[f"fix_p{p}_c7"]["series"][0]["species"][1]["kinetic"])
        for p in (16, 32, 64, 128)
    ]
    assert kikes_c7[0] < kikes_c7[1] < kikes_c7[2] < kikes_c7[3], f"c=7 ki/ke not monotonic: {kikes_c7}"
    assert kikes_c7[0] < 0.40 and kikes_c7[3] > 0.95

    # Verify revision1_systematics (dx=0.0625 runs, estimator spread, and spectral fit ranges)
    r1 = summary["revision1_systematics"]
    assert "statistical sampling SEs only" in r1["stat_se_note"]
    sys_out = {}
    for cid in (0, 3, 4, 7):
        sc = r1["cases"][f"c{cid}"]
        s16 = summary["strata"][2 * cid]
        s32 = summary["strata"][2 * cid + 1]
        ex = summary["extrapolations"][cid]
        i16, e16 = s16["dEk_i_mean"], s16["dEk_e_mean"]
        i32, e32 = s32["dEk_i_mean"], s32["dEk_e_mean"]
        arch_p128 = (1.75 * i32 - 0.75 * i16) / (1.75 * e32 - 0.75 * e16)
        assert math.isclose(sc["archive_extrap_0"], ex["ki_over_ke_extrap_0"], rel_tol=1e-9, abs_tol=1e-12)
        assert math.isclose(sc["archive_extrap_0_stat_se"], ex["ki_over_ke_extrap_0_se"], rel_tol=1e-9, abs_tol=1e-12)
        assert math.isclose(sc["archive_fit_pred_ppc128"], arch_p128, rel_tol=1e-9, abs_tol=1e-12)

        def ctrl_dk(name):
            ser = full[name]["series"]
            return (
                ser[-1]["species"][0]["kinetic"] - ser[0]["species"][0]["kinetic"],
                ser[-1]["species"][1]["kinetic"] - ser[0]["species"][1]["kinetic"],
                ser[-1]["Etot"] - ser[0]["Etot"],
                ser[-1]["Eb"] - ser[0]["Eb"],
                ser[-1]["Ee"] - ser[0]["Ee"],
            )

        dk16 = ctrl_dk(f"fix_p16_c{cid}")
        dk32 = ctrl_dk(f"fix_p32_c{cid}")
        dk64 = ctrl_dk(f"fix_p64_c{cid}")
        dk128 = ctrl_dk(f"fix_p128_c{cid}")
        p128 = ctrl_dk(f"p0_p128_c{cid}")
        dx06 = ctrl_dk(f"dx0625_p16_c{cid}")
        ext_16_32 = (2.0 * dk32[0] - dk16[0]) / (2.0 * dk32[1] - dk16[1])
        ext_32_64 = (2.0 * dk64[0] - dk32[0]) / (2.0 * dk64[1] - dk32[1])
        ext_64_128 = (2.0 * dk128[0] - dk64[0]) / (2.0 * dk128[1] - dk64[1])
        xs = [1.0 / 16.0, 1.0 / 32.0, 1.0 / 64.0, 1.0 / 128.0]
        _, a_i, _ = ols_fit(xs, [dk16[0], dk32[0], dk64[0], dk128[0]])
        _, a_e, _ = ols_fit(xs, [dk16[1], dk32[1], dk64[1], dk128[1]])
        ols_all = a_i / a_e
        sub128 = (dk128[0] - p128[0]) / (dk128[1] - p128[1])
        dx06_kike = dx06[0] / dx06[1]

        assert math.isclose(sc["ctrl_fix_ki_over_ke"]["128"], dk128[0] / dk128[1], rel_tol=1e-9, abs_tol=1e-12)
        assert math.isclose(sc["ctrl_extrap_16_32"], ext_16_32, rel_tol=1e-9, abs_tol=1e-12)
        assert math.isclose(sc["ctrl_extrap_32_64"], ext_32_64, rel_tol=1e-9, abs_tol=1e-12)
        assert math.isclose(sc["ctrl_extrap_64_128"], ext_64_128, rel_tol=1e-9, abs_tol=1e-12)
        assert math.isclose(sc["ctrl_ols_16_128"], ols_all, rel_tol=1e-9, abs_tol=1e-12)
        assert math.isclose(sc["ctrl_fix_minus_p0_ki_over_ke"]["128"], sub128, rel_tol=1e-9, abs_tol=1e-12)
        assert math.isclose(sc["dx0625_p16_ki_over_ke"], dx06_kike, rel_tol=1e-9, abs_tol=1e-12)
        assert math.isclose(sc["dx0625_dEtot_drop_ratio"], dk16[2] / dx06[2], rel_tol=1e-9, abs_tol=1e-12)
        ests0125 = [ex["ki_over_ke_extrap_0"], ext_16_32, ext_32_64, ext_64_128, ols_all, sub128]
        ests_all = ests0125 + [dx06_kike]
        assert math.isclose(sc["sys_range_dx0125"][0], min(ests0125), rel_tol=1e-9, abs_tol=1e-12)
        assert math.isclose(sc["sys_range_dx0125"][1], max(ests0125), rel_tol=1e-9, abs_tol=1e-12)
        assert math.isclose(sc["sys_range_incl_dx0625_p16"][0], min(ests_all), rel_tol=1e-9, abs_tol=1e-12)
        assert math.isclose(sc["sys_range_incl_dx0625_p16"][1], max(ests_all), rel_tol=1e-9, abs_tol=1e-12)
        sys_out[cid] = sc

    # Verify spectral fit ranges directly from controls (long_fix_c0..c7) and summary
    arch_sr = r1["spectral_fit_ranges"]["archive_ppc32_t133"]
    long_sr = r1["spectral_fit_ranges"]["long_fix_t333"]
    arch_fits = summary["spectral_fits_archive_ppc32"]
    assert arch_sr["n_fitted"] == len(arch_fits) == 16
    assert math.isclose(arch_sr["r2_mb_min"], min(x["r2_mb"] for x in arch_fits), rel_tol=1e-9)
    assert math.isclose(arch_sr["r2_mb_max"], max(x["r2_mb"] for x in arch_fits), rel_tol=1e-9)
    assert math.isclose(arch_sr["r2_pl_min"], min(x["r2_pl"] for x in arch_fits), rel_tol=1e-9)
    assert math.isclose(arch_sr["r2_pl_max"], max(x["r2_pl"] for x in arch_fits), rel_tol=1e-9)
    assert math.isclose(arch_sr["power_law_index_min"], min(x["power_law_index"] for x in arch_fits), rel_tol=1e-9)
    assert math.isclose(arch_sr["power_law_index_max"], max(x["power_law_index"] for x in arch_fits), rel_tol=1e-9)

    recomputed_long = []
    for cid in range(8):
        ser_end = full[f"long_fix_c{cid}"]["series"][-1]
        for sp_i in (0, 1):
            spec = ser_end["species"][sp_i]["spectrum"]
            pts = [10.0 ** (-7.0 + (k + 0.5) / 8.0) for k, h in enumerate(spec) if 10.0 ** (-7.0 + (k + 0.5) / 8.0) >= 0.006 and h >= 1e-6]
            if len(pts) >= 4:
                recomputed_long.append(fit_spec(spec, 0.006, 1e-6))
    assert long_sr["n_fitted"] == len(recomputed_long) == len(summary["spectral_fits_long_t333"]) == 15
    assert math.isclose(long_sr["r2_mb_min"], min(x["r2_mb"] for x in recomputed_long), rel_tol=1e-9)
    assert math.isclose(long_sr["r2_mb_max"], max(x["r2_mb"] for x in recomputed_long), rel_tol=1e-9)
    assert math.isclose(long_sr["r2_pl_min"], min(x["r2_pl"] for x in recomputed_long), rel_tol=1e-9)
    assert math.isclose(long_sr["r2_pl_max"], max(x["r2_pl"] for x in recomputed_long), rel_tol=1e-9)
    assert math.isclose(long_sr["power_law_index_min"], min(x["p"] for x in recomputed_long), rel_tol=1e-9)
    assert math.isclose(long_sr["power_law_index_max"], max(x["p"] for x in recomputed_long), rel_tol=1e-9)

    return {
        "total_runs": len(cases),
        "total_snapshots": n_snaps,
        "max_gauss": max_gauss,
        "max_divB": max_divB,
        "max_etot_resid": max_etot_resid,
        "max_rand_resid": max_rand_resid,
        "max_spec_drift": max_spec_drift,
        "max_dP": max_dP,
        "max_flux0_err": max_flux0_err,
        "ctrl_max_gauss": c_max_g,
        "ctrl_max_divB": c_max_d,
        "ctrl_max_work_err": c_max_we,
        "ctrl_max_epar_eperp_err": c_max_epe,
        "kikes_c7": kikes_c7,
        "sys_out": sys_out,
        "arch_sr": arch_sr,
        "long_sr": long_sr,
    }


def run_tamper_tests(shards: List[dict], controls: dict, summary: dict, data_manifest: dict) -> int:
    def mutate_shards(fn):
        s_copy = list(shards)
        sh0 = dict(shards[0])
        c_list = list(sh0["cases"])
        c0 = copy.deepcopy(c_list[0])
        c_list[0] = c0
        fn(c0, c_list)
        sh0["cases"] = c_list
        s_copy[0] = sh0
        return s_copy

    tests = [
        ("T1_flux0_e1p15", lambda c0, _: c0["series"][0].__setitem__("flux_range", c0["series"][0]["flux_range"] - 0.005)),
        ("T2_Etot_balance", lambda c0, _: c0["series"][-1].__setitem__("Etot", c0["series"][-1]["Etot"] + 1e-6)),
        ("T3_random_identity", lambda c0, _: c0["series"][-1]["species"][0].__setitem__("random", c0["series"][-1]["species"][0]["random"] + 1e-6)),
        ("T4_gauss_bound", lambda c0, _: c0["series"][-1].__setitem__("gauss", 1e-10)),
        ("T5_divB_bound", lambda c0, _: c0["series"][-1].__setitem__("divB", 1e-10)),
        ("T6_spectrum_drift", lambda c0, _: c0["series"][-1]["species"][0]["spectrum"].__setitem__(0, c0["series"][-1]["species"][0]["spectrum"][0] + 1e-3)),
        ("T7_momentum_drift", lambda c0, _: c0["series"][-1]["P"].__setitem__(0, c0["series"][-1]["P"][0] + 1e-3)),
        ("T8_nan_injection", lambda c0, _: c0["series"][-1].__setitem__("Eb", float("nan"))),
        ("T9_incomplete_flag", lambda c0, _: c0.__setitem__("complete", False)),
        ("T10_duplicate_key", lambda c0, cl: cl.__setitem__(1, copy.deepcopy(c0))),
    ]

    passed = 0
    for name, fn in tests:
        try:
            check_archive_and_summary(mutate_shards(fn), controls, summary)
        except AssertionError:
            passed += 1
            print(f"TAMPER {name}: REJECTED")
        else:
            raise SystemExit(f"FAIL: tamper test {name} was NOT rejected!")

    def check_expect_fail(name, fn):
        nonlocal passed
        try:
            fn()
        except AssertionError:
            passed += 1
            print(f"TAMPER {name}: REJECTED")
        else:
            raise SystemExit(f"FAIL: tamper test {name} was NOT rejected!")

    sm1 = copy.deepcopy(summary)
    sm1["strata"][15]["ki_over_ke"] += 0.01
    check_expect_fail("T11_summary_ki_ke", lambda: check_archive_and_summary(shards, controls, sm1))

    sm2 = copy.deepcopy(summary)
    sm2["extrapolations"][7]["dEtot_ratio_16_32"] += 0.05
    check_expect_fail("T12_summary_dEtot_ratio", lambda: check_archive_and_summary(shards, controls, sm2))

    cm1 = copy.deepcopy(controls)
    cm1["full_runs"]["fix_p32_c0"]["series"][-1]["species"][0]["work_exact"] += 1e-7
    check_expect_fail("T13_ctrl_work_exact", lambda: check_archive_and_summary(shards, cm1, summary))

    cm2 = copy.deepcopy(controls)
    cm2["full_runs"]["fix_p32_c0"]["series"][-1]["species"][1]["work_epar"] += 1e-7
    check_expect_fail("T14_ctrl_epar_eperp_sum", lambda: check_archive_and_summary(shards, cm2, summary))

    mm = copy.deepcopy(data_manifest)
    old = mm["files"]["solve.cpp.gz"]["raw_sha256"]
    mm["files"]["solve.cpp.gz"]["raw_sha256"] = ("0" if old[0] != "0" else "1") + old[1:]
    check_expect_fail("T15_manifest_sha256", lambda: verify_data_manifest(mm, DATA))

    sm3 = copy.deepcopy(summary)
    sm3["revision1_systematics"]["cases"]["c7"]["dx0625_p16_ki_over_ke"] -= 1.0
    check_expect_fail("T16_sys_dx0625_c7", lambda: check_archive_and_summary(shards, controls, sm3))

    sm4 = copy.deepcopy(summary)
    sm4["revision1_systematics"]["spectral_fit_ranges"]["long_fix_t333"]["power_law_index_max"] += 1.0
    check_expect_fail("T17_spectral_long_range", lambda: check_archive_and_summary(shards, controls, sm4))

    return passed


def main() -> int:
    data_manifest = json.loads((DATA / "manifest.json").read_text(encoding="utf-8"))
    solve_md5, solve_fixed_sha = verify_data_manifest(data_manifest, DATA)
    print(f"DATA_MANIFEST: OK (8 gz files, {data_manifest['total_gz_bytes']} gz / {data_manifest['total_raw_bytes']} raw bytes)")
    print(f"SOLVE_CPP_MD5: {solve_md5} (shared fam03: PC-8963 #7317, PC-755 #7336, PC-4227 #7345, PC-3172 #7366)")
    print(f"SOLVE_FIXED_SHA256: {solve_fixed_sha}")

    shards = [json.loads(gzip.decompress((DATA / f"results_{i}.json.gz").read_bytes())) for i in range(4)]
    controls = json.loads(gzip.decompress((DATA / "controls.json.gz").read_bytes()))
    summary = json.loads((ROOT / "summary.json").read_text(encoding="utf-8"))
    st = check_archive_and_summary(shards, controls, summary)

    print(f"ARCHIVE: {st['total_runs']}/512 complete, failed=0, {st['total_snapshots']} snapshots")
    print(
        f"INVARIANTS: max_gauss={st['max_gauss']:.4e} max_divB={st['max_divB']:.4e} "
        f"max_etot_resid={st['max_etot_resid']:.4e} max_rand_resid={st['max_rand_resid']:.4e} "
        f"max_spec_drift={st['max_spec_drift']:.4e} max_dP={st['max_dP']:.4e} max_flux0_err={st['max_flux0_err']:.4e}"
    )
    print(
        f"CONTROLS: 118 full + 41 early | max_gauss={st['ctrl_max_gauss']:.4e} max_divB={st['ctrl_max_divB']:.4e} "
        f"max_work_err={st['ctrl_max_work_err']:.4e} max_epar_eperp_err={st['ctrl_max_epar_eperp_err']:.4e}"
    )
    print(f"ANALYTIC_INIT: flux0(e=1.15)={FLUX0_E1P15:.10f} flux0(e=1.00)={FLUX0_E1P00:.10f} step1_dEb_jpert={STEP1_PRED_JP:.4e} psi_up={PSI_UP:.6f}")
    print("STRATA_PPC_SUMMARY:")
    for e in summary["extrapolations"]:
        cid = e["case"]
        s16 = summary["strata"][2 * cid]
        s32 = summary["strata"][2 * cid + 1]
        print(
            f"  c={cid} g={e['guide']:.1f} b={e['beta']:.2f} b_lobe={e['beta_lobe_rec']:.4f} | "
            f"dEt/|dEb|=({100*s16['dEtot_over_abs_dEb']:.1f}%,{100*s32['dEtot_over_abs_dEb']:.1f}%) | "
            f"ki/ke=({s16['ki_over_ke']:.3f},{s32['ki_over_ke']:.3f}->extrap {e['ki_over_ke_extrap_0']:.3f}+/-{e['ki_over_ke_extrap_0_se']:.3f}) | "
            f"frac(Bi,Be,Ri,Re)=({e['frac_Bi']:+.3f},{e['frac_Be']:+.3f},{e['frac_Ri']:+.3f},{e['frac_Re']:+.3f})"
        )
    print(f"C7_PPC_KI_KE_FINITE_DX0125: ppc=16,32,64,128 -> {[round(x, 3) for x in st['kikes_c7']]} (stat SE only on extrap; NOT converged in dx)")
    for cid in (3, 7):
        sc = st["sys_out"][cid]
        print(
            f"C{cid}_SYSTEMATICS: arch_inf={sc['archive_extrap_0']:.3f}+/-{sc['archive_extrap_0_stat_se']:.3f}(stat) "
            f"arch_pred128={sc['archive_fit_pred_ppc128']:.3f} fix_p128={sc['ctrl_fix_ki_over_ke']['128']:.3f} "
            f"extrap_64_128={sc['ctrl_extrap_64_128']:.3f} fix_minus_p0_128={sc['ctrl_fix_minus_p0_ki_over_ke']['128']:.3f} "
            f"dx0625_p16={sc['dx0625_p16_ki_over_ke']:.3f} "
            f"sys_dx0125=[{sc['sys_range_dx0125'][0]:.2f},{sc['sys_range_dx0125'][1]:.2f}] "
            f"sys_incl_dx0625=[{sc['sys_range_incl_dx0625_p16'][0]:.2f},{sc['sys_range_incl_dx0625_p16'][1]:.2f}]"
        )
    a_sr, l_sr = st["arch_sr"], st["long_sr"]
    print(
        f"SPECTRAL_RANGES_T133: n={a_sr['n_fitted']}/16 MB_R2={a_sr['r2_mb_min']:.5f}-{a_sr['r2_mb_max']:.5f} "
        f"PL_R2={a_sr['r2_pl_min']:.5f}-{a_sr['r2_pl_max']:.5f} p={a_sr['power_law_index_min']:.2f}-{a_sr['power_law_index_max']:.2f}"
    )
    print(
        f"SPECTRAL_RANGES_T333: n={l_sr['n_fitted']}/16 MB_R2={l_sr['r2_mb_min']:.5f}-{l_sr['r2_mb_max']:.5f} "
        f"PL_R2={l_sr['r2_pl_min']:.5f}-{l_sr['r2_pl_max']:.5f} p={l_sr['power_law_index_min']:.2f}-{l_sr['power_law_index_max']:.2f}"
    )
    print("TAMPER_TESTS:")
    n_tamper = run_tamper_tests(shards, controls, summary, data_manifest)
    print(f"VERDICT: PASS ({n_tamper}/{n_tamper} tamper tests rejected)")
    return 0


if __name__ == "__main__":
    sys.exit(main())

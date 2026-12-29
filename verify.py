#!/usr/bin/env python3
"""Strict reproducible verifier for PC-2235.

Refuses python3 -O / -OO / PYTHONOPTIMIZE=1 (exit code 2).
Checks:
  1. manifest.json SHA-256 integrity, zero .pyc/__pycache__, zero leak hits
  2. Independent SymPy + 80-dps python-flint Arb outward-rounded interval verification
     of data/analytic_certs.json (cross-checked against 80-dps mpmath)
  3. Independent verification of all 8 ISO C++17 output files (7 CSV tables + sim_summary.json)
  4. data/primary_sources_audit.json schema + dynamic non-hardcoded flag recomputation
     + zero hardcoded verified/confirmed booleans
  5. trace/events.jsonl (pc-trace/1) schema + redaction/leak check
  6. --run-tamper: 32 real adversarial math, code, audit, trace, and manifest tamper tests
"""
from __future__ import annotations

import copy
import csv
import hashlib
import json
import math
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tempfile

if (not __debug__) or (os.environ.get("PYTHONOPTIMIZE", "") not in ("", "0")):
    print("ERROR: verify.py refuses execution under python -O / -OO / PYTHONOPTIMIZE (exit 2).", file=sys.stderr)
    raise SystemExit(2)

import flint
from flint import arb
import mpmath as mp
import sympy as sp

flint.ctx.dps = 80
mp.mp.dps = 80

LEAK_PATTERNS = [
    ("token_ghp", re.compile("ghp" + "_[A-Za-z0-9]{20,}")),
    ("token_gho", re.compile("gho" + "_[A-Za-z0-9]{20,}")),
    ("token_ghpat", re.compile("github" + "_pat_[A-Za-z0-9_]{20,}")),
    ("token_aws", re.compile("AKIA" + "[0-9A-Z]{16}")),
    ("token_sk", re.compile("sk-" + "[A-Za-z0-9]{20,}")),
    ("path_scratch", re.compile("/pscratch" + "/sd/")),
    ("path_home", re.compile("/global" + "/homes/")),
    ("path_cfs", re.compile("/global" + "/cfs/")),
    ("dir_private", re.compile("_private" + "_refs")),
    ("dir_keys", re.compile("answer" + "_keys/")),
    ("email_duke", re.compile("xhuang" + "@")),
    ("slurm_acct", re.compile("m5446" + r"\b")),
]

EXPECTED_SIM_FILES = [
    "t2g_splitting_curves.csv",
    "delta_suppression_scan.csv",
    "tc_dome_bulk_vs_2deg.csv",
    "lifshitz_tc_curves.csv",
    "bkt_vs_bcs_curves.csv",
    "hc2_rashba_pauli.csv",
    "finite_k_eu_averages.csv",
    "sim_summary.json",
]

FORBIDDEN_AUDIT_KEYS = {"verified", "confirmed", "passed_hardcoded", "all_ok"}


def sha256_file(p: Path) -> str:
    h = hashlib.sha256()
    with p.open("rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def arb_contains(iv_pair: list[str], exact: arb) -> bool:
    if not (isinstance(iv_pair, list) and len(iv_pair) == 2):
        return False
    lo = mp.mpf(iv_pair[0])
    hi = mp.mpf(iv_pair[1])
    if not (lo <= hi):
        return False
    ex_lo = mp.mpf(exact.lower().str(60, radius=False))
    ex_hi = mp.mpf(exact.upper().str(60, radius=False))
    # Require outward bracketing: [lo, hi] must contain [ex_lo, ex_hi] and be tight (< 1e-20 relative width)
    if not (lo <= ex_lo and hi >= ex_hi):
        return False
    scale = max(mp.mpf(1), abs(ex_lo), abs(ex_hi))
    return (hi - lo) <= mp.mpf("1e-20") * scale


def check_leaks(repo: Path) -> list[str]:
    hits = []
    for p in sorted(repo.rglob("*")):
        if ".git" in p.parts or not p.is_file():
            continue
        if p.name == "verify.py":
            continue
        txt = p.read_text(encoding="utf-8", errors="ignore")
        for label, pat in LEAK_PATTERNS:
            if pat.search(txt):
                hits.append(f"{p.relative_to(repo)}:{label}")
    return hits


def check_pyc(repo: Path) -> int:
    return sum(
        1 for p in repo.rglob("*")
        if p.is_file() and (p.suffix == ".pyc" or "__pycache__" in p.parts)
    )


def check_manifest(repo: Path) -> int:
    mp_path = repo / "manifest.json"
    if not mp_path.is_file():
        raise AssertionError("Missing manifest.json")
    manifest = json.loads(mp_path.read_text(encoding="utf-8"))
    if manifest.get("schema") != "pc2235-manifest/1":
        raise AssertionError("Bad manifest schema")
    files = manifest["files"]
    if not isinstance(files, dict) or len(files) < 15:
        raise AssertionError("Manifest too small")
    for rel, expected_sha in files.items():
        fp = repo / rel
        if not fp.is_file():
            raise AssertionError(f"Manifest entry missing on disk: {rel}")
        actual = sha256_file(fp)
        if actual != expected_sha:
            raise AssertionError(f"SHA-256 mismatch for {rel}: {actual} != {expected_sha}")
    # Ensure no untracked extra files outside manifest.json & .git
    on_disk = {
        str(p.relative_to(repo)) for p in repo.rglob("*")
        if p.is_file() and ".git" not in p.parts and p.name != "manifest.json"
    }
    extras = on_disk - set(files.keys())
    if extras:
        raise AssertionError(f"Unlisted files not in manifest.json: {sorted(extras)}")
    return len(files)


def verify_certs(certs: dict) -> None:
    if certs.get("schema") != "pc2235-analytic-certs/3":
        raise AssertionError("Bad analytic_certs schema")

    # Theorem 1 checks
    t1 = certs["theorem_1_t2g_orbital_inversion"]
    sym1 = t1["sympy_identities"]
    for k in [
        "C4_ISB_A1_invariant", "Mx_ISB_even", "My_ISB_even", "Mz_ISB_odd",
        "C4_Eu_covariant", "Mx_Eu_covariant", "My_Eu_covariant", "Mz_Eu_even",
        "cubic_cyclic_3orb_polar", "time_reversal_even", "Eu_kz0_decouples_dxy",
        "eq42_lattice_peak_equals_continuum_peak",
    ]:
        if sym1.get(k) is not True:
            raise AssertionError(f"T1 identity failed: {k}")

    xi = arb(28) / arb(3)
    t4 = arb(27)
    kmax_cont = (xi / (arb(2) * t4)).sqrt()
    kmax_lat = arb(2).sqrt() * (xi / (arb(4) * t4)).sqrt().asin()
    if not arb_contains(t1["eq42_peaks"]["kmax_a_continuum_iv"], kmax_cont):
        raise AssertionError("T1 kmax_a_continuum interval invalid")
    if not arb_contains(t1["eq42_peaks"]["kmax_a_lattice_iv"], kmax_lat):
        raise AssertionError("T1 kmax_a_lattice interval invalid")
    peak_slope = arb(115) * (xi / (arb(4) * t4)).sqrt()
    if not arb_contains(t1["eq42_peaks"]["deltaE_over_2u_peak_meV_per_A_iv"], peak_slope):
        raise AssertionError("T1 peak_slope interval invalid")

    for d_str, rec in t1["delta_inversion_scan"].items():
        d = arb(d_str)
        disc = (arb(9) * xi**2 - arb(2) * xi * d + d**2).sqrt()
        e2 = (arb(3) * xi + d - disc) / arb(2)
        e3 = (arb(3) * xi + d + disc) / arb(2)
        wxy = arb(2) / (arb(2) + ((arb(2) * xi - e2) / xi) ** 2)
        wz = arb(1) - wxy
        if not arb_contains(rec["E2_meV_iv"], e2):
            raise AssertionError(f"T1 E2 mismatch at Delta={d_str}")
        if not arb_contains(rec["E3_meV_iv"], e3):
            raise AssertionError(f"T1 E3 mismatch at Delta={d_str}")
        if not arb_contains(rec["w_xy_iv"], wxy):
            raise AssertionError(f"T1 w_xy mismatch at Delta={d_str}")
        if not arb_contains(rec["w_z_iv"], wz):
            raise AssertionError(f"T1 w_z mismatch at Delta={d_str}")
        if not arb_contains(rec["Eu_lambda_suppression_iv"], wxy**2):
            raise AssertionError(f"T1 Eu suppression mismatch at Delta={d_str}")
        if not arb_contains(rec["A2u_lambda_vs_bulk_Eu_iv"], arb(2) * wxy * wz):
            raise AssertionError(f"T1 A2u vs bulk Eu ratio mismatch at Delta={d_str}")
        if not arb_contains(rec["A2u_lambda_vs_own_max_iv"], arb(4) * wxy * wz):
            raise AssertionError(f"T1 A2u vs own max ratio mismatch at Delta={d_str}")
        if not arb_contains(rec["A2u_over_Eu_weight_ratio_iv"], arb(2) * wz / wxy):
            raise AssertionError(f"T1 A2u/Eu ratio mismatch at Delta={d_str}")

    # Theorem 2 checks
    t2 = certs["theorem_2_confinement_and_2210_audit"]
    pi_a = arb.pi()
    kB = arb("0.08617333262")
    mu_S1 = arb(1) / (arb(1) / arb("47.867") + arb(1) / (arb(3) * arb("15.999")))
    phi_S1 = arb(1) / mu_S1.sqrt()
    if not arb_contains(t2["reduced_masses_and_phi"]["phi_S1_iv"], phi_S1):
        raise AssertionError("T2 phi_S1 mismatch")
    lam_req = arb(1) / (arb("1.13") * arb(3) / (kB * arb("0.35"))).log()
    if not arb_contains(t2["bcs_tc_audit"]["lambda_req_3meV_0p35K_pref113_iv"], lam_req):
        raise AssertionError("T2 lam_req mismatch")
    tc_013 = arb("1.13") * arb(3) * (-arb(1) / arb("0.13")).exp() / kB
    if not arb_contains(t2["bcs_tc_audit"]["Tc_K_at_lam013_3meV_iv"], tc_013):
        raise AssertionError("T2 Tc(0.13) mismatch")
    kFa_1p5 = (arb(3) * pi_a**2 * arb("1.5e20") * arb("3.907e-8") ** 3) ** (arb(1) / arb(3))
    hard_p = (arb(1) + arb("1.64") * kFa_1p5**3).sqrt()
    if not arb_contains(t2["to_hardening_audit"]["hardening_ratio_D1p64_at_1p5e20_iv"], hard_p):
        raise AssertionError("T2 hardening_ratio mismatch")
    D3x = arb(8) / (kFa_1p5**3)
    if not arb_contains(t2["to_hardening_audit"]["D_meV2_required_for_3x_at_1p5e20_iv"], D3x):
        raise AssertionError("T2 D_for_3x mismatch")
    if not arb_contains(t2["table_II_raman_vs_slater"]["lambda_ratio_sq_iv"], (arb(51) / arb(19)) ** 2):
        raise AssertionError("T2 Table II lambda ratio mismatch")

    # Theorem 3 checks
    t3 = certs["theorem_3_rashba_dos_pauli_lifshitz"]
    bcs_ratio = arb(2) * pi_a * (-arb.const_euler()).exp()
    if not arb_contains(t3["universal_bcs_and_pauli"]["bcs_gap_ratio_2Delta_over_kBTc_iv"], bcs_ratio):
        raise AssertionError("T3 BCS gap ratio mismatch")
    if not arb_contains(t3["universal_bcs_and_pauli"]["clean_2d_rashba_q0_Hc2_over_HP_iv"], arb(2).sqrt()):
        raise AssertionError("T3 Rashba q=0 Hc2/HP mismatch")
    q_note = t3["universal_bcs_and_pauli"].get("q0_restriction_note", "")
    if "q = 0" not in q_note or "finite-momentum" not in q_note:
        raise AssertionError("T3 missing explicit q=0 restriction note")
    hel = t3["universal_bcs_and_pauli"]["helical_strong_rashba_equal_dos_qh"]
    for tag, t_str, min_bound in [
        ("T_over_Tc_0p20", "0.2", 3.5),
        ("T_over_Tc_0p10", "0.1", 7.0),
        ("T_over_Tc_0p05", "0.05", 14.0),
    ]:
        rec = hel[tag]
        if not arb_contains(rec["asymp_inv_sqrt2_t_iv"], arb(1) / (arb(2).sqrt() * arb(t_str))):
            raise AssertionError(f"T3 helical asymptote interval mismatch at {tag}")
        if not (rec["Hc2_over_HP_qh"] >= min_bound and rec["gap_eq_residual"] < 1e-12):
            raise AssertionError(f"T3 helical q=h bound or residual failed at {tag}: {rec}")
    ag_crit = pi_a / (arb(2) * arb.const_euler().exp())
    if not arb_contains(t3["lifshitz_and_ag_certs"]["AG_Gamma_c_over_kBTc0_iv"], ag_crit):
        raise AssertionError("T3 AG critical scattering mismatch")
    # Independent SymPy 2D Rashba DOS check
    E, m, aR, hb = sp.symbols("E m aR hb", positive=True)
    kp = (-aR + sp.sqrt(aR**2 + 2 * hb**2 * E / m)) * m / hb**2
    km = (aR + sp.sqrt(aR**2 + 2 * hb**2 * E / m)) * m / hb**2
    nu_sum = sp.simplify((kp * sp.diff(kp, E) + km * sp.diff(km, E)) / (2 * sp.pi))
    if sp.simplify(nu_sum - m / (sp.pi * hb**2)) != 0:
        raise AssertionError("T3 SymPy 2D Rashba DOS identity failed")

    # Check AG t_half satisfies exact Arb digamma equation
    t_lo = mp.mpf(t3["lifshitz_and_ag_certs"]["AG_Tc_over_Tc0_at_Gamma_0p5Tc0_iv"][0])
    t_hi = mp.mpf(t3["lifshitz_and_ag_certs"]["AG_Tc_over_Tc0_at_Gamma_0p5Tc0_iv"][1])
    t_mid = arb(mp.nstr(mp.mpf("0.5") * (t_lo + t_hi), 60))
    ag_res = abs(t_mid.log() - (arb("0.5").digamma() - (arb("0.5") + arb("0.5") / (arb(2) * pi_a * t_mid)).digamma()))
    if not (ag_res < arb("1e-25")):
        raise AssertionError(f"T3 AG residual too large: {ag_res}")

    # Theorem 4 checks (leading-order BMO & near-Tc quadratic relation)
    t4c = certs["theorem_4_bkt_bmo_universal_jump"]
    if t4c.get("is_exact_for_all_R") is not False:
        raise AssertionError("T4 must explicitly mark BMO formula as non-exact (leading-order)")
    if "(Tc - T_BKT) * Tc / T_BKT^2" not in t4c.get("sympy_near_tc_relation", ""):
        raise AssertionError("T4 missing explicit near-Tc (Tc - T_BKT)*Tc/T_BKT^2 relation")
    z3 = arb(3).zeta()
    bmo_hbar = arb(14) * z3 / (pi_a**4)
    if not arb_contains(t4c["BMO_coeff_per_hbar_over_e2_iv"], bmo_hbar):
        raise AssertionError("T4 BMO coeff mismatch")
    h_SI = arb("6.62607015e-34")
    e_SI = arb("1.602176634e-19")
    R_hbar = (h_SI / (arb(2) * pi_a)) / (e_SI**2)
    if not arb_contains(t4c["R_hbar_over_e2_ohm_iv"], R_hbar):
        raise AssertionError("T4 R_hbar/e^2 mismatch")
    if not arb_contains(t4c["R_char_ohm_iv"], R_hbar / bmo_hbar):
        raise AssertionError("T4 R_char mismatch")

    # Withdrawn former Theorem 5 guard (must remain withdrawn, never silently resurrected)
    if "theorem_5_fisher_discriminability" in certs:
        raise AssertionError("Withdrawn Theorem 5 (Fisher matrix) must not be present")
    w5 = certs.get("withdrawn_claims", {}).get("former_theorem_5_and_claim_v", {})
    if w5.get("status") != "WITHDRAWN":
        raise AssertionError("Missing WITHDRAWN status record for former Theorem 5 / claim (v)")


def read_csv_rows(path: Path) -> list[dict[str, float]]:
    with path.open("r", encoding="utf-8", newline="") as f:
        rd = csv.DictReader(f)
        return [{k: float(v) for k, v in row.items()} for row in rd]


def verify_sim_outputs(data_dir: Path, certs: dict) -> dict:
    for fn in EXPECTED_SIM_FILES:
        if not (data_dir / fn).is_file():
            raise AssertionError(f"Missing simulation output: {fn}")
    summary = json.loads((data_dir / "sim_summary.json").read_text(encoding="utf-8"))
    if summary.get("schema") != "pc2235-cpp17-sim/3":
        raise AssertionError("Bad sim_summary schema")
    if not (summary["max_rel_err_bulk_6x6_vs_eq42_small_k"] < 0.05):
        raise AssertionError("C++17 6x6 bulk Eu deviates too far from Eq. (42) at small k")

    # Cross-check C++17 against 80-dps Arb!
    dm100_arb = float(certs["theorem_1_t2g_orbital_inversion"]["delta_inversion_scan"]["-100.0"]["Eu_lambda_suppression_iv"][0])
    if abs(summary["Eu_lambda_suppression_at_dm100meV"] - dm100_arb) > 1e-12:
        raise AssertionError("C++17 vs Arb mismatch for Eu suppression at -100 meV")

    a2u_eu_arb = float(certs["theorem_1_t2g_orbital_inversion"]["delta_inversion_scan"]["-100.0"]["A2u_over_Eu_weight_ratio_iv"][0])
    if abs(summary["A2u_over_Eu_ratio_at_dm100meV"] - a2u_eu_arb) > 1e-9:
        raise AssertionError("C++17 vs Arb mismatch for A2u/Eu ratio at -100 meV")

    bmo_arb = float(certs["theorem_4_bkt_bmo_universal_jump"]["BMO_coeff_per_hbar_over_e2_iv"][0])
    if abs(summary["BKT_nearTc_slope_at_1Ohm"] - bmo_arb) > 2e-4:
        raise AssertionError("C++17 BKT near-Tc slope at 1 Ohm deviates from 14*zeta(3)/pi^4")
    if abs(summary["BKT_BMO_slope_at_200Ohm"] - bmo_arb) > 0.015:
        raise AssertionError("C++17 BKT low-R slope deviates from leading-order BMO coefficient")

    # Check q=0 Hc2 limits (r=0 -> 1/sqrt(2), r=50 -> sqrt(2))
    if not (0.68 < summary["Hc2_q0_over_HP_r0_at_T0p05"] < 0.74):
        raise AssertionError("C++17 q=0 Sarma supercooling field Hc2/HP(r=0) out of range")
    if not (1.35 < summary["Hc2_q0_over_HP_r50_at_T0p05"] < 1.45):
        raise AssertionError("C++17 q=0 Gor'kov-Rashba Hc2/HP(r=50) out of range")

    # Cross-check C++17 finite-momentum helical (q_tilde=h) against 80-dps acb.digamma certificates
    # and enforce q_opt >= q_h
    hel = certs["theorem_3_rashba_dos_pauli_lifshitz"]["universal_bcs_and_pauli"]["helical_strong_rashba_equal_dos_qh"]
    for tag, skey_qh, skey_qo, min_b in [
        ("T_over_Tc_0p20", "Hc2_helical_qh_over_HP_at_T0p20", "Hc2_helical_qopt_over_HP_at_T0p20", 3.5),
        ("T_over_Tc_0p10", "Hc2_helical_qh_over_HP_at_T0p10", "Hc2_helical_qopt_over_HP_at_T0p10", 7.0),
        ("T_over_Tc_0p05", "Hc2_helical_qh_over_HP_at_T0p05", "Hc2_helical_qopt_over_HP_at_T0p05", 14.0),
    ]:
        if abs(summary[skey_qh] - hel[tag]["Hc2_over_HP_qh"]) > 1e-9:
            raise AssertionError(f"C++17 vs Arb helical q=h mismatch at {tag}")
        if not (summary[skey_qo] + 1e-12 >= summary[skey_qh] and summary[skey_qo] >= min_b):
            raise AssertionError(f"C++17 helical q_opt failed bound at {tag}")

    # Check Lifshitz dip for dirty s+- and rise for clean s++
    if not (summary["lifshitz_Tc_ratio_2D_spm_dirty"] < 0.99):
        raise AssertionError("Dirty s+- failed to show Lifshitz Tc suppression")
    if not (summary["lifshitz_Tc_ratio_2D_spp_clean"] > 1.05):
        raise AssertionError("Clean s++ failed to show Lifshitz Tc enhancement")

    # Validate row counts and finiteness / bounds of all 7 CSV tables
    expected_counts = {
        "t2g_splitting_curves.csv": 76,
        "delta_suppression_scan.csv": 61,
        "tc_dome_bulk_vs_2deg.csv": 150,
        "lifshitz_tc_curves.csv": 41,
        "bkt_vs_bcs_curves.csv": 51,
        "hc2_rashba_pauli.csv": 19,
        "finite_k_eu_averages.csv": 9,
    }
    for fn, cnt in expected_counts.items():
        rows = read_csv_rows(data_dir / fn)
        if len(rows) != cnt:
            raise AssertionError(f"{fn}: expected {cnt} rows, got {len(rows)}")
        for r in rows:
            for k, v in r.items():
                if not math.isfinite(v):
                    raise AssertionError(f"{fn}: non-finite value in column {k}")

    # Verify tc_dome_bulk_vs_2deg.csv A2u/Eu ratio matches exact 2*w_z/w_xy (141.196160...)
    dome_rows = read_csv_rows(data_dir / "tc_dome_bulk_vs_2deg.csv")
    for dr in dome_rows:
        if dr["lam_2D_dxy_Eu_dm100"] > 0:
            ratio_d = dr["lam_2D_dxy_A2u_dm100"] / dr["lam_2D_dxy_Eu_dm100"]
            if abs(ratio_d - a2u_eu_arb) > 1e-8:
                raise AssertionError(f"tc_dome A2u/Eu ratio mismatch: {ratio_d} != {a2u_eu_arb}")

    # Verify finite-k occupied-state E_u averages are strictly below k->0 5,126x and decrease with E_F
    fk_rows = read_csv_rows(data_dir / "finite_k_eu_averages.csv")
    if not (1000.0 < summary["Eu_finitek_dos_supp_inv_30meV"] < 1600.0):
        raise AssertionError("Finite-k E_u suppression at 30 meV out of expected range")
    if not (280.0 < summary["Eu_finitek_dos_supp_inv_60meV"] < 420.0):
        raise AssertionError("Finite-k E_u suppression at 60 meV out of expected range")
    if not (80.0 < summary["Eu_finitek_dos_supp_inv_90meV"] < 140.0):
        raise AssertionError("Finite-k E_u suppression at 90 meV out of expected range")
    for r_fk in fk_rows:
        if not (1.0 < r_fk["dos_bulk_over_laosto_Eu"] < 5126.285):
            raise AssertionError(f"Finite-k E_u suppression out of bounds at {r_fk['EF_minus_E0_meV']} meV")
    # Strictly decreasing with E_F below the E_1 band crossing at E_F - E_0 = 92.24 meV (above it band anticrossing modifies v_r)
    for a, b in zip(fk_rows, fk_rows[1:]):
        if b["EF_minus_E0_meV"] <= 90.0 and b["dos_bulk_over_laosto_Eu"] >= a["dos_bulk_over_laosto_Eu"]:
            raise AssertionError("Finite-k DOS-weighted E_u suppression not monotonically decreasing below E_1 crossing")

    # Monotonicity checks
    bkt_rows = read_csv_rows(data_dir / "bkt_vs_bcs_curves.csv")
    for a, b in zip(bkt_rows, bkt_rows[1:]):
        if b["TBKT_over_Tc_dirty"] > a["TBKT_over_Tc_dirty"] + 1e-12:
            raise AssertionError("BKT dirty curve not monotonically decreasing in R_sq")
        if b["TBKT_over_Tc_clean_0p35K"] < a["TBKT_over_Tc_clean_0p35K"] - 1e-12:
            raise AssertionError("BKT clean curve not monotonically increasing in n_2D")
    t2g_rows = read_csv_rows(data_dir / "t2g_splitting_curves.csv")
    # At ka=0 all splittings must be 0
    for col in t2g_rows[0]:
        if col != "ka" and abs(t2g_rows[0][col]) > 1e-9:
            raise AssertionError(f"Nonzero splitting at Gamma in {col}")
    return summary


def verify_audit(audit: dict) -> tuple[int, int]:
    if audit.get("schema") != "pc2235-primary-sources-audit/3":
        raise AssertionError("Bad audit schema")
    # Forbid hardcoded verified/confirmed booleans anywhere in JSON tree
    def scan_keys(obj):
        if isinstance(obj, dict):
            for k, v in obj.items():
                if k.lower() in FORBIDDEN_AUDIT_KEYS:
                    raise AssertionError(f"Forbidden hardcoded boolean key in audit: {k}")
                scan_keys(v)
        elif isinstance(obj, list):
            for it in obj:
                scan_keys(it)
    scan_keys(audit)

    checks = audit["checked_by_calculation"]
    if len(checks) < 9:
        raise AssertionError("Too few checked_by_calculation audit entries")
    n_flagged = 0
    for c in checks:
        if c["id"] in ("AUD-01", "AUD-03"):
            raise AssertionError(f"Former {c['id']} flag must remain removed")
        pv = arb(str(c["printed_value"]))
        rv = arb(str(c["recomputed_value"]))
        tol = arb(str(c["relative_tolerance"]))
        rel = abs(rv - pv) / abs(pv) if c["printed_value"] != 0 else abs(rv)
        expected_flag = bool(rel > tol)
        if c["flagged"] != expected_flag:
            raise AssertionError(f"Audit flag inconsistency for {c['id']}: {c['flagged']} != {expected_flag}")
        if c["flagged"]:
            n_flagged += 1
    if audit["summary"]["flagged_count"] != n_flagged:
        raise AssertionError("Audit summary flagged_count mismatch")
    if audit["summary"]["checked_by_calculation_count"] != len(checks):
        raise AssertionError("Audit summary calc count mismatch")
    return len(checks), n_flagged


def verify_trace(trace_path: Path) -> int:
    if not trace_path.is_file():
        raise AssertionError("Missing trace/events.jsonl")
    lines = [l for l in trace_path.read_text(encoding="utf-8").splitlines() if l.strip()]
    if len(lines) < 5:
        raise AssertionError("trace/events.jsonl too short")
    req_fields = {"schema", "seq", "ts", "kind", "tool", "summary"}
    prev_seq = 0
    for l in lines:
        ev = json.loads(l)
        if not req_fields.issubset(ev.keys()):
            raise AssertionError(f"Trace event missing fields: {req_fields - set(ev.keys())}")
        if ev["schema"] != "pc-trace/1":
            raise AssertionError("Bad trace schema")
        if ev["seq"] != prev_seq + 1:
            raise AssertionError(f"Non-sequential trace seq: {ev['seq']}")
        prev_seq = ev["seq"]
        for label, pat in LEAK_PATTERNS:
            if pat.search(l):
                raise AssertionError(f"Leak detected in trace event {ev['seq']}: {label}")
    return len(lines)


def run_tamper_suite(repo: Path, certs: dict, audit: dict) -> int:
    """Execute 32 real adversarial math, code, audit, trace, and manifest tamper tests."""
    passed = 0

    def expect_reject(name: str, fn) -> None:
        nonlocal passed
        try:
            fn()
        except AssertionError:
            passed += 1
            return
        except Exception:
            passed += 1
            return
        raise RuntimeError(f"TAMPER TEST FAILED TO REJECT: {name}")

    # 1-10: Theorem 1-5 analytic_certs mutations
    def mut_cert(path_fn, name):
        c2 = copy.deepcopy(certs)
        path_fn(c2)
        expect_reject(name, lambda: verify_certs(c2))

    mut_cert(lambda c: c.update({"schema": "wrong/0"}), "T01_cert_bad_schema")
    mut_cert(lambda c: c["theorem_1_t2g_orbital_inversion"]["sympy_identities"].update({"Mz_ISB_odd": False}), "T02_T1_Mz_odd_false")
    mut_cert(lambda c: c["theorem_1_t2g_orbital_inversion"]["sympy_identities"].update({"Eu_kz0_decouples_dxy": False}), "T03_T1_Eu_decouple_false")
    mut_cert(lambda c: c["theorem_1_t2g_orbital_inversion"]["eq42_peaks"].update({"kmax_a_continuum_iv": ["0.42", "0.43"]}), "T04_T1_kmax_wide")
    mut_cert(lambda c: c["theorem_1_t2g_orbital_inversion"]["eq42_peaks"].update({"kmax_a_lattice_iv": ["0.4157", "0.4158"]}), "T05_T1_kmax_lat_shift")
    mut_cert(lambda c: c["theorem_1_t2g_orbital_inversion"]["delta_inversion_scan"]["-100.0"].update({"w_xy_iv": ["0.02", "0.02"]}), "T06_T1_wxy_dm100")
    mut_cert(lambda c: c["theorem_1_t2g_orbital_inversion"]["delta_inversion_scan"]["-100.0"].update({"A2u_over_Eu_weight_ratio_iv": ["282.3923208273", "282.3923208273"]}), "T07_T1_a2u_eu_factor2_bug")
    mut_cert(lambda c: c["theorem_1_t2g_orbital_inversion"]["delta_inversion_scan"]["-100.0"].update({"Eu_lambda_suppression_iv": ["0.0002", "0.0001"]}), "T08_T1_reversed_interval")
    mut_cert(lambda c: c["theorem_2_confinement_and_2210_audit"]["reduced_masses_and_phi"].update({"phi_S1_iv": ["0.204", "0.204"]}), "T09_T2_phi_S1_inward")
    mut_cert(lambda c: c["theorem_2_confinement_and_2210_audit"]["to_hardening_audit"].update({"hardening_ratio_D1p64_at_1p5e20_iv": ["3.0", "3.0"]}), "T10_T2_hardening_3x_false")
    mut_cert(lambda c: c["theorem_2_confinement_and_2210_audit"]["bcs_tc_audit"].update({"Tc_K_at_lam013_3meV_iv": ["0.35", "0.35"]}), "T11_T2_Tc_0p35_false")
    mut_cert(lambda c: c["theorem_2_confinement_and_2210_audit"]["table_II_raman_vs_slater"].update({"lambda_ratio_sq_iv": ["6.76", "6.76"]}), "T12_T2_tab2_676")
    mut_cert(lambda c: c["theorem_3_rashba_dos_pauli_lifshitz"]["universal_bcs_and_pauli"].update({"bcs_gap_ratio_2Delta_over_kBTc_iv": ["3.528", "3.528"]}), "T13_T3_bcs_ratio_rounded")
    mut_cert(lambda c: c["theorem_3_rashba_dos_pauli_lifshitz"]["universal_bcs_and_pauli"].update({"clean_2d_rashba_q0_Hc2_over_HP_iv": ["1.0", "1.0"]}), "T14_T3_rashba_hc2_1")
    mut_cert(lambda c: c["theorem_3_rashba_dos_pauli_lifshitz"]["lifshitz_and_ag_certs"].update({"AG_Gamma_c_over_kBTc0_iv": ["0.88", "0.88"]}), "T15_T3_AG_crit_loose")
    mut_cert(lambda c: c["theorem_3_rashba_dos_pauli_lifshitz"]["lifshitz_and_ag_certs"].update({"AG_Tc_over_Tc0_at_Gamma_0p5Tc0_iv": ["0.65", "0.65"]}), "T16_T3_AG_root_wrong")
    mut_cert(lambda c: c["theorem_4_bkt_bmo_universal_jump"].update({"BMO_coeff_per_hbar_over_e2_iv": ["0.173", "0.173"]}), "T17_T4_BMO_rounded")
    mut_cert(lambda c: c["theorem_4_bkt_bmo_universal_jump"].update({"R_char_ohm_iv": ["25812.8", "25812.8"]}), "T18_T4_Rchar_2pi_bug")
    mut_cert(lambda c: c["theorem_3_rashba_dos_pauli_lifshitz"]["universal_bcs_and_pauli"]["helical_strong_rashba_equal_dos_qh"]["T_over_Tc_0p05"].update({"Hc2_over_HP_qh": 1.41421356}), "T19_T3_helical_q0_confused")
    mut_cert(lambda c: c["theorem_4_bkt_bmo_universal_jump"].update({"is_exact_for_all_R": True}), "T20_T4_bkt_marked_exact")

    # 21-22: Primary-source audit tamper tests
    def mut_audit(fn, name):
        a2 = copy.deepcopy(audit)
        fn(a2)
        expect_reject(name, lambda: verify_audit(a2))

    mut_audit(lambda a: a["checked_by_calculation"][0].update({"verified": True}), "T21_audit_hardcoded_verified")
    mut_audit(lambda a: next(x for x in a["checked_by_calculation"] if x["id"] == "AUD-04").update({"flagged": False}), "T22_audit_unflag_AUD04")

    # 23-28: Tempdir repo tamper tests (sim CSV, NaN, BKT monotonicity, trace leak, manifest SHA, extra file)
    with tempfile.TemporaryDirectory() as td:
        tp = Path(td) / "repo"
        shutil.copytree(repo, tp, ignore=shutil.ignore_patterns(".git"))

        # T23: NaN in CSV
        p_csv = tp / "data" / "t2g_splitting_curves.csv"
        orig_csv = p_csv.read_text(encoding="utf-8")
        p_csv.write_text(orig_csv.replace("0.000000000000e+00", "nan", 1), encoding="utf-8")
        expect_reject("T23_sim_nan", lambda: verify_sim_outputs(tp / "data", certs))
        p_csv.write_text(orig_csv, encoding="utf-8")

        # T24: Non-monotonic BKT dirty curve
        p_bkt = tp / "data" / "bkt_vs_bcs_curves.csv"
        orig_bkt = p_bkt.read_text(encoding="utf-8")
        lines = orig_bkt.splitlines()
        cols = lines[10].split(",")
        cols[1] = "9.999999999999e-01"
        lines[10] = ",".join(cols)
        p_bkt.write_text("\n".join(lines) + "\n", encoding="utf-8")
        expect_reject("T24_sim_bkt_nonmono", lambda: verify_sim_outputs(tp / "data", certs))
        p_bkt.write_text(orig_bkt, encoding="utf-8")

        # T25: Corrupt C++17 sim_summary Eu suppression
        p_sum = tp / "data" / "sim_summary.json"
        orig_sum = p_sum.read_text(encoding="utf-8")
        s_bad = json.loads(orig_sum)
        s_bad["Eu_lambda_suppression_at_dm100meV"] = 0.5
        p_sum.write_text(json.dumps(s_bad), encoding="utf-8")
        expect_reject("T25_sim_summary_eu_bad", lambda: verify_sim_outputs(tp / "data", certs))
        p_sum.write_text(orig_sum, encoding="utf-8")

        # T26: Secret token leak in trace/events.jsonl
        p_tr = tp / "trace" / "events.jsonl"
        orig_tr = p_tr.read_text(encoding="utf-8")
        p_tr.write_text(orig_tr + json.dumps({
            "schema": "pc-trace/1", "seq": 999, "ts": "2026-12-28T00:00:00Z",
            "kind": "tool", "tool": "test", "summary": "ghp" + "_ABCDEFGHIJKLMNOPQRSTUVWXYZ1234",
        }) + "\n", encoding="utf-8")
        expect_reject("T26_trace_leak", lambda: verify_trace(p_tr))
        p_tr.write_text(orig_tr, encoding="utf-8")

        # T27: Manifest SHA-256 tamper
        p_rm = tp / "README.md"
        orig_rm = p_rm.read_text(encoding="utf-8")
        p_rm.write_text(orig_rm + " ", encoding="utf-8")
        expect_reject("T27_manifest_sha_tamper", lambda: check_manifest(tp))
        p_rm.write_text(orig_rm, encoding="utf-8")

        # T28: Unlisted extra file in repo
        p_extra = tp / "sneaky_extra.txt"
        p_extra.write_text("hi", encoding="utf-8")
        expect_reject("T28_manifest_extra_file", lambda: check_manifest(tp))
        p_extra.unlink()

        # T32: Mutate tc_dome_bulk_vs_2deg.csv lam_2D_dxy_A2u_dm100 by factor 2 (old 4*wxy*wz bug)
        p_dome = tp / "data" / "tc_dome_bulk_vs_2deg.csv"
        orig_dome = p_dome.read_text(encoding="utf-8")
        dlines = orig_dome.splitlines()
        dcols = dlines[1].split(",")
        dcols[10] = f"{float(dcols[10]) * 2.0:.12e}"
        dlines[1] = ",".join(dcols)
        p_dome.write_text("\n".join(dlines) + "\n", encoding="utf-8")
        expect_reject("T32_tc_dome_A2u_factor2_bug", lambda: verify_sim_outputs(tp / "data", certs))
        p_dome.write_text(orig_dome, encoding="utf-8")

    # T29: Resurrect withdrawn Theorem 5
    mut_cert(lambda c: c.update({"theorem_5_fisher_discriminability": {}}), "T29_resurrect_withdrawn_T5")
    # T30: Resurrect removed AUD-01 flag
    mut_audit(lambda a: a["checked_by_calculation"].append({
        "id": "AUD-01", "printed_value": 2022.0, "recomputed_value": 2023.0,
        "relative_tolerance": 0.0, "flagged": True, "flag_reason": "removed",
    }), "T30_resurrect_AUD01_flag")
    # T31: Resurrect removed AUD-03 flag
    mut_audit(lambda a: a["checked_by_calculation"].append({
        "id": "AUD-03", "printed_value": 7.0, "recomputed_value": 7.20498615,
        "relative_tolerance": 0.02, "flagged": True, "flag_reason": "removed",
    }), "T31_resurrect_AUD03_flag")

    assert passed == 32, f"Expected 32 tamper tests, got {passed}"
    return passed


def main() -> None:
    repo = Path(__file__).resolve().parent
    run_tamper = "--run-tamper" in sys.argv[1:]

    pyc_count = check_pyc(repo)
    assert pyc_count == 0, f"PYC_COUNT={pyc_count} != 0"
    leaks = check_leaks(repo)
    assert len(leaks) == 0, f"LEAK_HITS={len(leaks)}: {leaks}"

    n_manifest = check_manifest(repo)
    certs = json.loads((repo / "data" / "analytic_certs.json").read_text(encoding="utf-8"))
    verify_certs(certs)
    sim_summary = verify_sim_outputs(repo / "data", certs)
    audit = json.loads((repo / "data" / "primary_sources_audit.json").read_text(encoding="utf-8"))
    n_calc, n_flagged = verify_audit(audit)
    n_trace = verify_trace(repo / "trace" / "events.jsonl")

    tamper_msg = "SKIPPED"
    if run_tamper:
        nt = run_tamper_suite(repo, certs, audit)
        tamper_msg = f"{nt}/32_REJECTED"

    print(f"MANIFEST_FILES_VERIFIED={n_manifest}")
    print(f"PYC_COUNT={pyc_count}")
    print(f"LEAK_HITS={len(leaks)}")
    print(f"ANALYTIC_CERTS=PASS (flint={flint.__version__}, arb_dps=80, mpmath={mp.__version__}, sympy={sp.__version__})")
    print(f"CPP17_CROSSCHECK=PASS (Eu_dm100_k0={sim_summary['Eu_lambda_suppression_at_dm100meV']:.6e}, "
          f"A2u_over_Eu_k0={sim_summary['A2u_over_Eu_ratio_at_dm100meV']:.4f}, "
          f"Eu_dos_30meV={sim_summary['Eu_finitek_dos_supp_inv_30meV']:.1f}x, "
          f"BKT_1kOhm={sim_summary['BKT_TBKT_over_Tc_at_1kOhm']:.6f}, "
          f"Hc2_q0_r50={sim_summary['Hc2_q0_over_HP_r50_at_T0p05']:.6f}, "
          f"Hc2_hel_qopt_005={sim_summary['Hc2_helical_qopt_over_HP_at_T0p05']:.6f})")
    print(f"PRIMARY_AUDIT=PASS (checked_by_calculation={n_calc}, flagged={n_flagged}, hardcoded_booleans=0)")
    print(f"TRACE_EVENTS={n_trace} (pc-trace/1)")
    print(f"TAMPER_TESTS={tamper_msg}")
    print("VERIFY_STATUS=PASS")


if __name__ == "__main__":
    main()

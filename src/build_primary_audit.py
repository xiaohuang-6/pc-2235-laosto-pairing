#!/usr/bin/env python3
"""Dynamic, non-hardcoded primary-source audit for PC-2235.

Every entry in `checked_by_calculation` recomputes its check directly from exact
formulas using 80-dps python-flint Arb arithmetic and programmatically sets
`flagged = (abs(rel_err) > tol)` (or metadata mismatch). Zero hardcoded
`verified`/`confirmed` booleans exist anywhere in this file or its output.

Refuses python -O / -OO / PYTHONOPTIMIZE (exit code 2).
"""
from __future__ import annotations

import json
import os
from pathlib import Path
import sys

if (not __debug__) or (os.environ.get("PYTHONOPTIMIZE", "") not in ("", "0")):
    print("ERROR: build_primary_audit.py refuses python -O / -OO / PYTHONOPTIMIZE.", file=sys.stderr)
    raise SystemExit(2)

import flint
from flint import arb

flint.ctx.dps = 80

ROOT = Path(__file__).resolve().parent.parent
OUT = ROOT / "data" / "primary_sources_audit.json"


def fnum(x: arb, digits: int = 8) -> float:
    return float(x.mid().str(digits, radius=False))


def make_calc_entry(
    aid: str,
    source: str,
    location: str,
    printed_claim: str,
    printed_val: float,
    recomputed: arb,
    rel_tol: float,
    note: str,
) -> dict:
    pv = arb(str(printed_val))
    rel_err = abs(recomputed - pv) / abs(pv) if printed_val != 0 else abs(recomputed)
    flagged = bool(rel_err > arb(str(rel_tol)))
    return {
        "id": aid,
        "source": source,
        "location": location,
        "printed_claim": printed_claim,
        "printed_value": printed_val,
        "recomputed_value": fnum(recomputed, 10),
        "relative_discrepancy": fnum(rel_err, 6),
        "relative_tolerance": rel_tol,
        "flagged": flagged,
        "flag_reason": "relative_discrepancy_exceeds_tolerance" if flagged else None,
        "note": note,
    }


def main() -> None:
    pi_a = arb.pi()
    m_Ti, m_O, m_Sr = arb("47.867"), arb("15.999"), arb("87.62")
    xi = arb(28) / arb(3)
    t4 = arb(27)
    a_cm = arb("3.907e-8")
    kB = arb("0.08617333262")

    checks = []

    # AUD-02: 2210.05753 Eq. (44) k_max * a = sqrt(xi / (2*t4)) ~ 0.42
    # (Former AUD-01 catalogue-year flag was removed in revision 1 because the problem card
    #  lists arXiv year 2022 and explicitly notes the journal version came later; see MAN-12.)
    # (Former AUD-03 flag was removed in revision 2 because Eq. (39) states |g_R|=2.6|g_S1|
    #  with 2.6^2 = 6.76 rounding to 7, and rounded Table II integers 51, 19 admit [6.71, 7.75]; see MAN-13.)
    kmax_a = (xi / (arb(2) * t4)).sqrt()
    checks.append(make_calc_entry(
        "AUD-02",
        "arXiv:2210.05753v2",
        "Eq. (44), p. 12",
        "k_max * a = sqrt(xi / (2*t4)) approx 0.42 (3*xi=28 meV, t4=27 meV)",
        0.42,
        kmax_a,
        0.02,
        "Exact sqrt(14)/9 = 0.415740; rounds cleanly to 0.42 (1.01% rounding difference).",
    ))

    # AUD-04: 2210.05753 p. 13 TO hardening parametrization D = 1.64 meV^2 at n_e = 1.5e20 cm^-3
    kFa_1p5 = (arb(3) * pi_a**2 * arb("1.5e20") * a_cm**3) ** (arb(1) / arb(3))
    hard_printed = (arb(1) + arb("1.64") * kFa_1p5**3).sqrt()
    checks.append(make_calc_entry(
        "AUD-04",
        "arXiv:2210.05753v2",
        "Sec. VI.B, p. 13 (visually inspected PDF PNG)",
        "sqrt(omega_TO^2 + D*(k_F a)^3) with D=1.64 meV^2 gives 3x hardening at n_e=1.5e20 cm^-3 (omega_TO=1 meV)",
        3.0,
        hard_printed,
        0.05,
        "At n_e=1.5e20 cm^-3, k_F a=0.6422, so sqrt(1+1.64*(k_F a)^3)=1.1977 (NOT 3.0). Reaching 3.0x at 1.5e20 requires D=30.20 meV^2; D=1.64 reaches 3.0x only at k_F a=1.696 (n_e=2.76e21 cm^-3).",
    ))

    # AUD-05: 2210.05753 p. 14 BCS Tc at lambda_max = 0.13 vs target Tc = 0.35 K (omega_TO = 3 meV)
    tc_013 = arb("1.13") * arb(3) * (-arb(1) / arb("0.13")).exp() / kB
    checks.append(make_calc_entry(
        "AUD-05",
        "arXiv:2210.05753v2",
        "Sec. VI.C, p. 14 (visually inspected PDF PNG)",
        "lambda_max=0.13 is 'fairly close' to lambda_BCS=0.21 needed for Tc=0.35 K at hbar*omega_TO=3 meV",
        0.35,
        tc_013,
        0.20,
        "Due to exponential BCS sensitivity, lambda=0.13 yields Tc=0.01795 K (19.5x lower than 0.35 K; using hardened 1.198 meV yields 0.00717 K, 48.8x lower).",
    ))

    # AUD-06: 2210.05753 p. 14 required lambda_BCS = 0.21 for Tc = 0.35 K at hbar*omega_TO = 3 meV
    lam_req = arb(1) / (arb("1.13") * arb(3) / (kB * arb("0.35"))).log()
    checks.append(make_calc_entry(
        "AUD-06",
        "arXiv:2210.05753v2",
        "Sec. VI.C, p. 14",
        "k_B Tc = 1.13 hbar*omega_TO exp(-1/lambda) with omega_TO=3 meV, Tc=0.35 K requires lambda=0.21",
        0.21,
        lam_req,
        0.02,
        "Recomputed lambda = 0.211773 (0.84% above rounded 0.21).",
    ))

    # AUD-07: 2210.05753 p. 9 Slater mode S1 reduced-mass factor phi_{alpha 1} = 0.204
    mu_S1 = arb(1) / (arb(1) / m_Ti + arb(1) / (arb(3) * m_O))
    phi_S1 = arb(1) / mu_S1.sqrt()
    checks.append(make_calc_entry(
        "AUD-07",
        "arXiv:2210.05753v2",
        "Sec. V, p. 9",
        "phi_{alpha 1} = sqrt(m_u / bar_mu_{S1}) = 0.204",
        0.204,
        phi_S1,
        0.01,
        "With IUPAC masses m_Ti=47.867, m_O=15.999 u: bar_mu_S1=23.966 u, phi_S1=0.20427 (0.13%).",
    ))

    # AUD-08: 2210.05753 p. 10 S2 mode reduced-mass factor phi_{alpha 2} = 0.148
    mu_S2 = arb(1) / (arb(1) / m_Sr + arb(1) / (m_Ti + arb(3) * m_O))
    phi_S2 = arb(1) / mu_S2.sqrt()
    checks.append(make_calc_entry(
        "AUD-08",
        "arXiv:2210.05753v2",
        "Sec. V, p. 10",
        "phi_{alpha 2} = sqrt(m_u / bar_mu_{S2}) = 0.148",
        0.148,
        phi_S2,
        0.01,
        "With IUPAC masses m_Sr=87.62, m_Ti=47.867, m_O=15.999 u: bar_mu_S2=45.778 u, phi_S2=0.14780 (0.14%).",
    ))

    # AUD-09: 1703.04716 (Thiemann et al. 2018) BCS gap ratio 2*Delta_0 / (k_B T_c) = 3.528
    bcs_ratio = arb(2) * pi_a * (-arb.const_euler()).exp()
    checks.append(make_calc_entry(
        "AUD-09",
        "arXiv:1703.04716 (PRL 120, 237002, 2018)",
        "p. 2",
        "weak-coupling BCS gap ratio 2*Delta_0 / (k_B Tc) = 3.528",
        3.528,
        bcs_ratio,
        0.005,
        "Exact 2*pi*exp(-gamma_E) = 3.527753 (0.007% difference).",
    ))

    # AUD-10: 1611.07763 (Valentinis et al. 2017) confinement thickness alpha*L_exp = 0.65 * 10 nm ~ 7 nm
    d_eff_nm = arb("0.65") * arb("10.0")
    checks.append(make_calc_entry(
        "AUD-10",
        "arXiv:1611.07763 (PRB 96, 094518, 2017)",
        "Fig. 3 caption, p. 4",
        "effective thickness alpha * L_exp approx 7 nm for alpha=0.65, L_exp=10 nm",
        7.0,
        d_eff_nm,
        0.08,
        "Exact product 0.65 * 10 nm = 6.5 nm (7.14% below rounded '~7 nm'; Fig. 3 specifically uses 6.8 nm).",
    ))

    # AUD-11: 2210.05753 p. 14 BCS prefactor 2*exp(gamma_E)/pi = 1.133866 vs printed 1.13
    bcs_pref_exact = arb(2) * arb.const_euler().exp() / pi_a
    checks.append(make_calc_entry(
        "AUD-11",
        "arXiv:2210.05753v2",
        "Sec. VI.C, p. 14",
        "weak-coupling BCS formula k_B Tc = 1.13 hbar*omega_TO exp(-1/lambda_BCS)",
        1.13,
        bcs_pref_exact,
        0.01,
        "Exact 2*exp(gamma_E)/pi = 1.133866 (0.34% above rounded 1.13).",
    ))

    manual_reading_only = [
        {
            "id": "MAN-01",
            "source": "arXiv:1912.01509v2 (Ann. Phys. 417, 168107, 2020)",
            "scope": "Card source 1; Sec. I (p. 3), Sec. III (p. 16), Sec. IV (pp. 16-18), Sec. V 'Relationship with LAO/STO' (pp. 19-20). Explicitly poses whether LAO/STO shares bulk STO's pairing mechanism or originates from the 2DEG.",
        },
        {
            "id": "MAN-02",
            "source": "arXiv:2109.13207 (Phys. Rev. B 105, 224503, 2022)",
            "scope": "Microscopic derivation of linear Rashba coupling to soft TO mode in incipient ferroelectrics; leading s-wave, sub-leading p-wave stronger than d-wave.",
        },
        {
            "id": "MAN-03",
            "source": "arXiv:2001.04919 (Phys. Rev. B 101, 174501, 2020)",
            "scope": "Anisotropic s-wave superconductivity mediated by cubic-symmetry ferroelectric fluctuations with SOC.",
        },
        {
            "id": "MAN-04",
            "source": "arXiv:1803.02389v3 (Phys. Rev. Lett. 121, 127002, 2018)",
            "scope": "Two-band BCS + interband impurity scattering model explaining Tc suppression across Lifshitz transitions in both bulk STO and LAO/STO via s+- to s++ crossover; lambda_11=lambda_22=0.13, |lambda_12|=lambda_11/10, Omega_0/eps_0=5.",
        },
        {
            "id": "MAN-05",
            "source": "arXiv:1611.07763 (Phys. Rev. B 96, 094518, 2017)",
            "scope": "Quantum-confinement shape-resonance model connecting bulk STO and LAO/STO Tc domes with heavy-band dominance and finite square well.",
        },
        {
            "id": "MAN-06",
            "source": "arXiv:1404.4039 (Nat. Commun. 6, 6005, 2015)",
            "scope": "Oxide-interface topological superconductivity and unconventional singlet-triplet mixed pairing under broken inversion symmetry.",
        },
        {
            "id": "MAN-07",
            "source": "arXiv:1904.11113 (Phys. Rev. B 100, 094504, 2019)",
            "scope": "Multiorbital ferroelectric superconductivity in doped STO with SOC and polar order.",
        },
        {
            "id": "MAN-08",
            "source": "arXiv:2211.05056 (J. Phys. Mater. 6, 014007, 2023)",
            "scope": "Anisotropic Rashba coupling to polar modes in KTaO3 (comparison platform).",
        },
        {
            "id": "MAN-09",
            "source": "arXiv:2508.05075 (Aug 2025 preprint)",
            "scope": "Latest LAO/STO (111) pairing-symmetry study comparing interlayer vs intralayer pairing (double-dome extended s-wave); confirms pairing mechanism remains actively investigated.",
        },
        {
            "id": "MAN-10",
            "source": "arXiv:2510.25655 (Phys. Rev. Research 8, 013087, 2026)",
            "scope": "Latest DFPT spin-dependent anisotropic Rashba electron-phonon coupling in KTaO3; confirms generalization of TO Rashba pairing to oxide interfaces remains open.",
        },
        {
            "id": "MAN-11",
            "source": "Crossref-verified DOIs: 10.1088/1361-6633/aa892d (Pai 2018), 10.1073/pnas.1713916115 (Swartz 2018), 10.1103/PhysRevB.96.014513 (Kuerten 2017)",
            "scope": "Verified bibliographic metadata via Crossref REST API. Unrelated search hit arXiv:1704.02325 (GR Minkowski functionals) was rejected and deleted prior to extraction; unverified DOI 10.1038/nature12595 (Dror 2013 GPCR) was rejected and excluded.",
        },
        {
            "id": "MAN-12",
            "source": "arXiv:2210.05753 bibliographic timeline / Crossref 10.1103/PhysRevResearch.5.023177",
            "scope": "Unflagged bibliographic note: arXiv v1 submitted 2022-10-11 (v2 2023-04-21), journal version Phys. Rev. Research 5, 023177 issued 2023-06-20. Former AUD-01 flag removed in revision 1 because the problem card states 'arXiv, later Phys. Rev. Research 5, 023177, 2022'.",
        },
        {
            "id": "MAN-13",
            "source": "arXiv:2210.05753v2 Table II & Eq. (39), p. 10",
            "scope": "Unflagged rounding consistency note: Eq. (39) states |g(R)| = 2.6 |g(S1)| and lambda(R) approx 7 lambda(S1); 2.6^2 = 6.76 rounds to 7, and the rounded Table II integers 51 (+/-0.5) and 19 (+/-0.5) span [50.5/19.5, 51.5/18.5] = [2.5897, 2.7838] and squared [6.7068, 7.7495] (7.2050 lies inside). Former AUD-03 flag removed in revision 2.",
        },
    ]

    n_flagged = sum(1 for c in checks if c["flagged"])
    payload = {
        "schema": "pc2235-primary-sources-audit/3",
        "flint_version": flint.__version__,
        "arb_dps": 80,
        "summary": {
            "checked_by_calculation_count": len(checks),
            "flagged_count": n_flagged,
            "manual_reading_only_count": len(manual_reading_only),
        },
        "checked_by_calculation": checks,
        "manual_reading_only": manual_reading_only,
    }
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    print(f"WROTE {OUT} (calc={len(checks)}, flagged={n_flagged}, manual={len(manual_reading_only)})")


if __name__ == "__main__":
    main()

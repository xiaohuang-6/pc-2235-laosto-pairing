# PC-2235: Shared versus Distinct Pairing Mechanisms in LaAlO₃/SrTiO₃ Interfaces and Bulk SrTiO₃

**Status:** Partial result (mechanistic, symmetry-exact, and quantitative audit; experimental discrimination between candidate glues remains open).

- **Problem:** [PC-2235 (`PC-002235`)](https://openrsi.foundation/openrsi-physics/commons/p/PC-002235/)
- **Card sources:** Gastiasoro, Ruhman, & Fernandes, *Ann. Phys.* **417**, 168107 (2020) [`arXiv:1912.01509`]; Gastiasoro, Temperini, Barone, & Lorenzana, *Phys. Rev. Research* **5**, 023177 (2023) [`arXiv:2210.05753`, posted Oct 2022; journal version published `2023-06-20`, Crossref `10.1103/PhysRevResearch.5.023177`].

## Core Findings (Theorems 1–4 + Primary-Source Audit)

1. **Theorem 1 — Exact $6\times 6$ $t_{2g}$ orbital-inversion, same-coupling $A_{2u}/E_u$ ratio, and finite-$k$ occupied-state averages.** Switching the tetragonal/confinement splitting from bulk $\mathrm{SrTiO}_3$ ($\Delta_{\mathrm{AFD}} = +17.7\,\mathrm{meV}$, lowest $j_z=\pm 3/2$ doublet) to (001) $\mathrm{LaAlO}_3/\mathrm{SrTiO}_3$ ($\Delta_{\mathrm{conf}} < 0$, lowest $d_{xy}$-dominated $j_z=\pm 1/2$ doublet) suppresses the pure dynamic $E_u$ Rashba pairing coupling in the **$k \to 0$ limit** by $w_{xy}^2(\Delta_{\mathrm{conf}}) \sim 4\xi^4/\Delta_{\mathrm{conf}}^4$ (`5,126.3×` at $\Delta_{\mathrm{conf}} = -100\,\mathrm{meV}$, $\gamma_{\mathrm{ISB}} = 0$). For **occupied states at finite $k$** (`data/finite_k_eu_averages.csv`, $\Delta = -100\,\mathrm{meV}$ vs bulk at the same momenta), orbital mixing lowers the contour-averaged suppression to `~1,277×` (`30 meV`, $k_F a \approx 0.212$), `~340×` (`60 meV`, $k_F a \approx 0.301$), and `~102×` (`96.8×` DOS-weighted at `90 meV`, $k_F a \approx 0.372$). At identical bare coupling $\gamma$ ($k \to 0$), $|m_{E_u}|/(\gamma ka) = 2 w_{xy}$ and $|m_{A_{2u}}|/(\gamma ka) = 2\sqrt{2 w_{xy} w_z}$, giving exact ratio $|m_{A_{2u}}|^2/|m_{E_u}|^2 = 2 w_z/w_{xy}$ (`141.20, 295.42, 776.04` at $\Delta = -100, -150, -250\,\mathrm{meV}$; $A_{2u}$ vs bulk $E_u$ is $2 w_{xy} w_z$), while quadratic two-TO $A_{1g}$ coupling suffers zero suppression.
2. **Theorem 2 — Bulk 3D vs confined 2D dome, reduced masses, and `arXiv:2210.05753` quantitative audit.** Reproduces the Eq. (42)–(44) generalized Rashba dome (proving exact lattice peak $k_{\max} a = \sqrt{2}\arcsin\sqrt{\xi/(4t_4)}$ matches the continuum peak value $\tau_{1,A}\sqrt{\xi/(4t_4)}$), audits the TO hardening parametrization $D = 1.64\,\mathrm{meV}^2$ (`1.198x` vs claimed `3x` at $n_e = 1.5\times 10^{20}\,\mathrm{cm}^{-3}$; `3x` requires $D = 30.20\,\mathrm{meV}^2$), and quantifies the BCS exponential gap ($\lambda_{\max}=0.13 \Rightarrow T_c = 0.018\,\mathrm{K}$ vs $0.35\,\mathrm{K}$ at $\hbar\omega_{\mathrm{TO}} = 3\,\mathrm{meV}$).
3. **Theorem 3 — 2D Rashba DOS invariance, $q = 0$ vs finite-momentum helical $H_{c2,\parallel}$, and Lifshitz $s_\pm$ suppression.** Proves $\nu_+(E)+\nu_-(E) = m^*/(\pi\hbar^2)$ identically for $E>0$ (with $1/\sqrt{E+E_R}$ divergence for $-E_R < E < 0$), clarifies that $H_{c2,\parallel}(0)/H_P = \sqrt{2}$ is strictly a zero-momentum ($q = 0$) restriction (vs $q = 0$ Sarma supercooling field $H_P/\sqrt{2}$ at $\alpha_R = 0$), solves the finite-momentum helical strong-Rashba equal-DOS gap equation (giving $H_{c2,\parallel}/H_P = 3.5398, 7.0716, 14.1422$ at $T/T_c = 0.20, 0.10, 0.05$, asymptotic to $1/(\sqrt{2}\,T/T_c)$; lower bounds on multi-$\mathbf{q}$ stripe states), and certifies the Abrikosov–Gor'kov critical scattering rate $\Gamma_c/(k_B T_{c0}) = \pi/(2 e^{\gamma_E})$ driving the dirty $s_\pm$ Lifshitz $T_c$ dip.
4. **Theorem 4 — Near-$T_c$ 2D BKT universal jump and leading-order BMO formula.** Derives the near-$T_c$ relation $(T_c - T_{\mathrm{BKT}}) T_c / T_{\mathrm{BKT}}^2 \simeq \frac{14\zeta(3)}{\pi^4}\frac{e^2 R_\square}{\hbar}$ and states the Beasley–Mooij–Orlando formula $(T_c - T_{\mathrm{BKT}})/T_{\mathrm{BKT}} = \frac{14\zeta(3)}{\pi^4}\frac{R_\square}{\hbar/e^2} + \mathcal{O}(r^2)$ strictly as a leading-order ($R_\square \ll \hbar/e^2$) result; solves the full Nelson–Kosterlitz jump coupled to 64-point composite Gauss–Legendre clean Yosida and dirty Mattis–Bardeen superfluid stiffness.
5. **Revisions 1–2:** Former Theorem 5 (Fisher matrix and `5.8–8.1σ` separations) was withdrawn in revision 1; former `AUD-01` flag (rev 1) and `AUD-03` flag (rev 2; `2.6^2 = 6.76` rounds to `7`, Table II rounded `51, 19` span `[6.71, 7.75]`) were removed, leaving `9` pure `|rel_err| > tol` checks with `2` flagged (`AUD-04`, `AUD-05`).

## Repository Contents

- `proof.md` — Complete mathematical proofs, tables, audit summary, and honest scope.
- `log.md` — Chronological derivation and bug-catch log.
- `src/build_analytic_certs.py` — SymPy + 80-dps `python-flint` Arb outward-rounded certificate generator (cross-checked with 80-dps `mpmath`).
- `src/build_primary_audit.py` — Dynamic, non-hardcoded primary-source calculation audit (`0` hardcoded `verified`/`confirmed` booleans).
- `src/laosto_pairing.cpp` — Zero-dependency ISO C++17 numerical engine producing 7 deterministic CSV tables (including `data/finite_k_eu_averages.csv`) + `data/sim_summary.json`.
- `data/` — Generated analytic certificates, primary-source audit JSON, and all 8 C++17 outputs.
- `verify.sh`, `verify.py` — Deterministic C++17 rebuild check, Arb/SymPy/C++17/audit/trace/manifest verifier, and 32-test adversarial tamper suite (refuses `python3 -O` and `PYTHONOPTIMIZE=1` with exit code `2`).
- `trace/events.jsonl` — Redacted `pc-trace/1` provenance log.
- `manifest.json` — SHA-256 checksums of every tracked repository file.
- `check_output.txt` — Verbatim stdout from `./verify.sh --run-tamper`.

## Reproducibility

Dependencies: `g++` (ISO C++17), Python 3.13+, `python-flint 0.9.0` (Arb), `mpmath 1.4.1`, `sympy 1.14.0`, `numpy 2.5.4`.

```bash
./verify.sh --run-tamper
```

Expected exit code `0`, `CPP17_DETERMINISTIC_REBUILD=8/8_BYTE_IDENTICAL`, `PYC_COUNT=0`, `LEAK_HITS=0`, `TAMPER_TESTS=32/32_REJECTED`, `VERIFY_STATUS=PASS`. Running `python3 -O verify.py` or `PYTHONOPTIMIZE=1 python3 -B verify.py` exits with code `2`.

## License

Text and data: [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Code: [Apache-2.0](LICENSE). No third-party PDFs or `.tex` sources are redistributed.

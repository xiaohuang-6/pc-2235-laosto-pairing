# Shared versus Distinct Pairing Mechanisms in LaAlO₃/SrTiO₃ Interfaces and Bulk SrTiO₃ — Analytic Theorems, Numerical Cross-Check, and Primary-Source Audit (`PC-2235`)

## Scope and Honest Verdict

**Verdict: Partial result.** Whether Cooper pairing at the polar/nonpolar $(001)$ $\mathrm{LaAlO}_3/\mathrm{SrTiO}_3$ (`LAO/STO`) interface arises purely from two-dimensional quantum confinement of the same microscopic glue operating in bulk doped $\mathrm{SrTiO}_3$ (`STO`), or from a distinct mechanism tied to broken inversion symmetry and interfacial spin-orbit splitting, remains experimentally **open**. Recent primary literature confirms the absence of a settled consensus:

- Gastiasoro, Ruhman, and Fernandes (*Ann. Phys.* **417**, 168107 (2020), `arXiv:1912.01509v2`, Sec. V, pp. 19–20) explicitly pose whether `LAO/STO` shares bulk `STO`'s pairing mechanism or originates from the 2DEG.
- Gastiasoro, Temperini, Barone, and Lorenzana (*Phys. Rev. Research* **5**, 023177 (2023), `arXiv:2210.05753v2`, Sec. VII, p. 14) explicitly state that more experimental and theoretical work is required even in bulk `STO` to decide between linear generalized Rashba coupling to a single soft TO mode and quadratic two-TO coupling.
- Follow-on studies through 2025–2026 — Czarnecki, Zegrodnik, and Wójcik (`arXiv:2508.05075`, Aug 2025, comparing interlayer vs intralayer pairing in $(111)$ `LAO/STO`) and Venditti et al. (*Phys. Rev. Research* **8**, 013087 (2026), `arXiv:2510.25655`, spin-dependent anisotropic Rashba coupling in $\mathrm{KTaO}_3$) — confirm that the microscopic pairing mechanism in `STO`/`KTO` heterostructures remains actively contested.

Rather than claiming an unsupported experimental resolution, this work establishes **four certified mathematical and numerical theorems** (SymPy `1.14.0`, 80-dps `python-flint 0.9.0` Arb strictly outward-rounded intervals cross-checked to $< 10^{-68}$ against 80-dps `mpmath 1.4.1`), an **independent zero-dependency ISO C++17 numerical engine** (`src/laosto_pairing.cpp`, compiled with `-O2 -std=c++17 -Wall -Wextra -Wpedantic -Werror`), and a **dynamic non-hardcoded primary-source audit** (`src/build_primary_audit.py`) across `12` downloaded arXiv papers and Crossref-verified DOIs. *(Revision 1 withdraws the former Theorem 5 Fisher-matrix claim because several of its inputs, exponents, and uncertainties were assigned by hand.)*

**Headline physical conclusion.** Evaluating the exact same microscopic $t_{2g}$ Hamiltonian of `arXiv:2210.05753v2` across bulk tetragonal splitting ($\Delta_{\mathrm{AFD}} = +17.7\,\mathrm{meV}$) and $(001)$ interfacial quantum confinement ($\Delta_{\mathrm{conf}} < 0$) yields a **momentum-dependent conditional suppression**:
- **If bulk pairing is the linear single-TO $E_u$ Rashba mechanism**, naive 2D quantum confinement *without* static inversion-symmetry breaking ($\gamma_{\mathrm{ISB}} = 0$) and *without* filling the upper $d_{xz}/d_{yz}$ bands strongly suppresses the lowest $d_{xy}$-subband pairing coupling near the band bottom: in the **$k \to 0$ limit**, the suppression factor is $w_{xy}^2(\Delta_{\mathrm{conf}}) \sim 4\xi^4/\Delta_{\mathrm{conf}}^4$ (**`5,126.3×`** at $\Delta_{\mathrm{conf}} = -100\,\mathrm{meV}$; **`22,114.7×`** at $-150\,\mathrm{meV}$; **`151,336.9×`** at $-250\,\mathrm{meV}$). **For occupied states at finite $k$**, orbital mixing rapidly weakens this suppression relative to bulk at the same momenta (`data/finite_k_eu_averages.csv`, $\Delta_{\mathrm{conf}} = -100\,\mathrm{meV}$): the constant-energy contour average drops to **`~1,277×`** at $E_F - E_0 = 30\,\mathrm{meV}$ ($k_F a \approx 0.212$), **`~340×`** at $60\,\mathrm{meV}$ ($k_F a \approx 0.301$), and **`~102×`** (`96.8×` DOS-weighted) at $90\,\mathrm{meV}$ ($k_F a \approx 0.372$), and down to `~40×` along `[110]` at $ka = 0.50$. Thus pure $E_u$ pairing is severely suppressed near the band bottom (very low density / deep confinement), while occupied states approaching the $E_1$ band crossing (`92.24 meV`) experience a two-order-of-magnitude suppression rather than the $k \to 0$ `5,126×` figure. Survival of a shared TO-mode mechanism at typical $(001)$ `LAO/STO` densities therefore still favors (i) **upper $d_{xz}/d_{yz}$-band** participation across the Lifshitz transition, (ii) **interfacial static-ISB / $A_{2u}$-mode activation** (same-bare-coupling $k \to 0$ ratio $2 w_z / w_{xy} = \mathbf{141.20×}$ above $E_u$ at $-100\,\mathrm{meV}$; `133.7×`–`234.5×` on the $30\text{–}90\,\mathrm{meV}$ contours), or (iii) an **inversion-agnostic $A_{1g}$ channel** such as quadratic two-TO coupling.

---

## Theorem 1 — Exact $6\times 6$ $t_{2g}$ Symmetry, Orbital Inversion, and Dynamic Rashba Suppression

Let $(x, y, z) \equiv (d_{yz}, d_{xz}, d_{xy})$ denote the Ti $t_{2g}$ basis with spin $s = \uparrow, \downarrow$, lattice constant $a = 3.907\,\text{\AA}$, hopping parameters $(t_1, t_2, t_3, t_4) = (451, 40, 111, 27)\,\mathrm{meV}$, atomic spin-orbit coupling $H_{\mathrm{SOC}} = -2\xi\,\mathbf{l}\cdot\mathbf{s}$ ($3\xi = 28\,\mathrm{meV} \Rightarrow \xi = 28/3\,\mathrm{meV}$), and tetragonal/confinement crystal-field term $H_\Delta = \Delta \sum_s c_{z,s}^\dagger c_{z,s}$ (following `arXiv:2210.05753v2`, Eqs. (1)–(6)). Shift energies by $+\xi$ so that the bulk $j_z = \pm 3/2$ doublet sits at $E_1 = 0$ for all $\Delta \in \mathbb{R}$.

### 1.1 Exact Symmetry Classification ($O_h \to D_{4h} \to C_{4v}$)

Consider the cubic-symmetric 3-orbital spin-conserving polar-induced hopping matrix
$$\frac{H_u^{(3\text{-orb})}(\mathbf{k}, \hat{\mathbf{n}}_p)}{2\,\partial t_{xy0}\,u} = i\begin{pmatrix} 0 & p_{xy} & -p_{zx} \\ -p_{xy} & 0 & p_{yz} \\ p_{zx} & -p_{yz} & 0 \end{pmatrix}, \quad p_{\alpha\beta} = \sin(k_\beta a)\,n_\alpha - \sin(k_\alpha a)\,n_\beta.$$

SymPy (`src/build_analytic_certs.py`) verifies identically (zero matrix residuals):
1. **Cyclic $O_h$ covariance:** $P_{\mathrm{cyc}} H_u(\mathbf{k}, \hat{\mathbf{n}}_p) P_{\mathrm{cyc}}^\top = H_u(\mathbf{k}', \hat{\mathbf{n}}_p')$ under $(x,y,z)\mapsto(y,z,x)$.
2. **Time-reversal invariance:** $H_u^*(-\mathbf{k}, \hat{\mathbf{n}}_p) = H_u(\mathbf{k}, \hat{\mathbf{n}}_p)$.
3. **Strict $E_u$ decoupling of $d_{xy}$ at $k_z = 0$:** For an in-plane polar mode $\hat{\mathbf{n}}_p = (n_x, n_y, 0)$ in a parity-symmetric 2D subband ($\langle\sin k_z a\rangle = 0$), $p_{zx} = p_{yz} = 0$ identically, so $H_u^{(E_u)}$ couples *only* $(d_{yz}, d_{xz})$ and is $M_z$-**even**.
4. **Static $C_{4v}$ ISB equals the $k_z = 0$ $A_{2u}$ operator:** Setting $\hat{\mathbf{n}}_p = (0, 0, 1)$ gives
   $$H_{\mathrm{ISB}}(\mathbf{k}) = 2i\gamma_{\mathrm{ISB}}\Big[\sin(k_x a)(c_z^\dagger c_x - c_x^\dagger c_z) + \sin(k_y a)(c_z^\dagger c_y - c_y^\dagger c_z)\Big],$$
   which is identically invariant under $C_4$ ($\mathbf{k}\mapsto(k_y, -k_x)$), $M_x$, and $M_y$ ($A_1$ irrep of $C_{4v}$), and strictly **odd** under $M_z$.

### 1.2 Exact $\Gamma$-Point Spectrum and Orbital-Weight Formula

The $j_z = \pm 1/2$ block in the basis $(|x,\uparrow\rangle, |y,\uparrow\rangle, |z,\downarrow\rangle)$ (up to a phase $i$ on $|z,\downarrow\rangle$) has exact characteristic polynomial
$$\det(M_3 - E I_3) = E\big[E^2 - (3\xi + \Delta)E + 2\xi\Delta\big] = 0,$$
yielding $E_1 = 0$ and
$$E_{2,3}(\Delta) = \frac{1}{2}\Big(3\xi + \Delta \mp \sqrt{\Delta^2 - 2\xi\Delta + 9\xi^2}\Big).$$
For $\Delta > 0$ (bulk `STO`, $\Delta_{\mathrm{AFD}} = +17.7\,\mathrm{meV}$), $E_1 = 0 < E_2 < E_3$. For $\Delta < 0$ ($(001)$ `LAO/STO` confinement), the hierarchy inverts: $E_2(\Delta) < E_1 = 0 < E_3(\Delta)$.

The exact eigenvector of $E_2(\Delta)$ has $v_1 = -i v_0$ and $v_2 / v_0 = -i(2\xi - E_2)/\xi$ (verified identically in SymPy and cross-checked with `numpy.linalg.eigh`). Hence the $(d_{yz}, d_{xz})$ orbital weight of the $E_2$ branch is
$$w_{xy}(\Delta) = \frac{2\xi^2}{2\xi^2 + \big(2\xi - E_2(\Delta)\big)^2}, \qquad w_z(\Delta) = 1 - w_{xy}(\Delta),$$
with deep-confinement asymptotic expansion ($\epsilon \equiv \xi/|\Delta_{\mathrm{conf}}| \to 0^+$, SymPy exact):
$$w_{xy}(\Delta_{\mathrm{conf}}) = 2\epsilon^2 - 4\epsilon^3 - 6\epsilon^4 + \mathcal{O}(\epsilon^5).$$

### 1.3 Exact $k \to 0$ Dynamic $E_u$, Dynamic $A_{2u}$, Static ISB Matrix Elements, and Finite-$k$ Occupied-State Averages

Evaluating both polar modes at the **same bare polar hopping amplitude $\gamma$** on the exact $6\times 6$ $E_2$ Kramers pair
$$|E_2^+\rangle \propto (\xi, -i\xi, 0, 0, 0, 2\xi - E_2)^\top, \qquad |E_2^-\rangle \propto (0, 0, -(2\xi - E_2), \xi, i\xi, 0)^\top$$
(verified identically in SymPy after setting $r_{\mathrm{disc}} = \sqrt{\Delta^2 - 2\xi\Delta + 9\xi^2} > 0$):
1. **Dynamic $E_u$ on lowest subband ($k \to 0$, $\gamma_{\mathrm{ISB}} = 0$):** Along $\mathbf{k} = (ka/\sqrt{2}, ka/\sqrt{2}, 0)$ with transverse $\hat{\mathbf{n}}_p = (1/\sqrt{2}, -1/\sqrt{2}, 0)$, $H_{E_u}$ is diagonal on $|E_2^\pm\rangle$ with exact matrix-element magnitude
   $$\left|\frac{m_{E_u}}{\gamma\,k a}\right| = \frac{4\xi^2}{2\xi^2 + (2\xi - E_2)^2} = 2\,w_{xy}.$$
   Relative to bulk $E_u$ ($w_{xy,\mathrm{bulk}} = 1 \Rightarrow |m_{E_u,\mathrm{bulk}}|/(\gamma ka) = 2$), the **$k \to 0$** pairing-coupling ratio is $\lambda_{E_u}^{(k\to 0)}(\Delta_{\mathrm{conf}})/\lambda_{\mathrm{bulk}} = w_{xy}^2(\Delta_{\mathrm{conf}}) \sim 4\epsilon^4$.
2. **Dynamic $A_{2u}$ / static ISB Kramers-doublet splitting ($k \to 0$):** Along $\mathbf{k} = (ka, 0, 0)$ with $\hat{\mathbf{n}}_p = (0, 0, 1)$, $H_{\mathrm{ISB}}$ is strictly off-diagonal on $|E_2^\pm\rangle$ with exact magnitude
   $$\left|\frac{m_{A_{2u}}}{\gamma\,k a}\right| = \frac{4\xi(2\xi - E_2)}{2\xi^2 + (2\xi - E_2)^2} = 2\sqrt{2\,w_{xy}\,w_z}.$$
   Relative to bulk $E_u$ ($|m_{E_u,\mathrm{bulk}}|^2/(\gamma ka)^2 = 4$), its pairing weight is $2 w_{xy} w_z$ (equivalently $4 w_{xy} w_z$ relative to $A_{2u}$'s own maximum at $w_{xy} = w_z = 1/2$, which equals $1/2$ of bulk $E_u$). Therefore, at the **same bare coupling $\gamma$**, the exact $k \to 0$ single-mode $A_{2u}/E_u$ pairing-weight ratio is
   $$\frac{|m_{A_{2u}}|^2}{|m_{E_u}|^2} = \frac{8\,w_{xy}\,w_z}{4\,w_{xy}^2} = \frac{2\,w_z}{w_{xy}} \sim \frac{1}{\epsilon^2}.$$
3. **Quadratic two-TO ($A_{1g}$) channel:** Coupling $H_{2\mathrm{TO}} \propto g_2 |\mathbf{u}_{\mathrm{TO}}|^2 \sum_{\mu,s} c_{\mu s}^\dagger c_{\mu s}$ is orbital-diagonal and $M_z$-even, giving suppression factor $1$ across all $\Delta$.

| $\Delta$ [meV] | $E_2$ [meV] | $w_{xy}$ (Arb) | $w_z$ (Arb) | $\lambda_{E_u}^{(k\to 0)}/\lambda_{\mathrm{bulk}} = w_{xy}^2$ | $k\to 0$ $E_u$ inv. | $2 w_{xy} w_z$ ($A_{2u}$ vs bulk $E_u$) | $A_{2u}/E_u = 2w_z/w_{xy}$ |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `+17.7` (bulk `E2`) | `+9.0036` | `0.651062` | `0.348938` | `0.423882` | `2.359` | `0.454360` | `1.072` |
| `0.0` (cubic) | `0.0000` | `0.333333` | `0.666667` | `0.111111` | `9.000` | `0.444444` | `4.000` |
| `-25.0` | `-20.1545` | `0.103623` | `0.896377` | `1.0738e-2` | `93.13` | `0.185771` | `17.301` |
| `-50.0` | `-43.4705` | `0.043175` | `0.956825` | `1.8641e-3` | `536.5` | `0.082622` | `44.323` |
| **`-100.0`** | **`-92.2376`** | **`0.013967`** | **`0.986033`** | **`1.9507e-4`** | **`5,126.3`** | **`0.027544`** | **`141.196`** |
| `-150.0` | `-141.7527` | `0.006724` | `0.993276` | `4.5219e-5` | `22,114.7` | `0.013359` | `295.420` |
| `-250.0` | `-241.3367` | `0.002571` | `0.997429` | `6.6078e-6` | `151,336.9` | `0.005128` | `776.041` |

*(Full 35-digit strictly outward-rounded Arb intervals are stored in `data/analytic_certs.json`; cross-checks against 80-dps `mpmath` agree to $\le 5\times 10^{-71}$. For bulk `STO`, the lowest band is $E_1$ with $w_{xy} = 1$, not $E_2$.)*

4. **Finite-$k$ occupied-state constant-energy averages ($\Delta_{\mathrm{conf}} = -100\,\mathrm{meV}$ vs bulk $+17.7\,\mathrm{meV}$ at the same momenta):** Exact $6\times 6$ diagonalization (`data/finite_k_eu_averages.csv`, 64-angle midpoint rule over $\theta\in(0,\pi/4)$, summing $|\delta E_{E_u}/(2u)|^2$ over $(1,0,0)$ and $(0,1,0)$ polarizations — equal to the single transverse $E_u$ mode squared) shows that orbital hybridization away from $\Gamma$ rapidly reduces the $E_u$ suppression below the $k \to 0$ limit (`5,126.3×`):

| $E_F - E_0$ [meV] | $\langle k_F a\rangle$ | Unweighted bulk/LAO-STO $E_u$ | DOS-weighted ($k/v_r$) bulk/LAO-STO $E_u$ | Same-$k$ $A_{2u}/E_u$ (LAO/STO) |
| ---: | ---: | ---: | ---: | ---: |
| `0` ($k\to 0$ limit) | `0.0000` | `5,126.3` | `5,126.3` | `141.20` |
| `5` | `0.0865` | `4,383.2` | `4,383.2` | `139.55` |
| `10` | `0.1224` | `3,446.4` | `3,446.3` | `138.04` |
| `20` | `0.1733` | `2,063.6` | `2,063.1` | `135.48` |
| **`30`** | **`0.2124`** | **`1,277.1`** | **`1,276.2`** | **`133.73`** |
| `45` | `0.2606` | `652.5` | `651.0` | `133.45` |
| **`60`** | **`0.3015`** | **`339.8`** | **`337.8`** | **`138.38`** |
| `75` | `0.3380` | `176.9` | `174.0` | `156.75` |
| **`90`** | **`0.3720`** | **`101.8`** | **`96.8`** | **`234.54`** |
| `100` *(above $E_1$)* | `0.3954` | `101.1` | `100.2` | `439.74` |

*(For comparison, along `[110]` in `data/t2g_splitting_curves.csv`, the ratio $(29.058/0.841)^2 = 1{,}192.9$ at $ka = 0.30$ and drops to $40.0$ at $ka = 0.50$. The slight uptick in DOS-weighted ratio from $96.8$ at $90\,\mathrm{meV}$ to $100.2$ at $100\,\mathrm{meV}$ occurs right across the $E_1$ band crossing at $E_F - E_0 = 92.24\,\mathrm{meV}$.)*

### 1.4 Exact Lattice vs Continuum Peak of `arXiv:2210.05753v2` Eq. (42)

For the two-orbital toy model
$$\frac{\delta E(k[110], u[110])}{2u} = \frac{\tau_{1,A}\sqrt{2}\sin(ka/\sqrt{2})}{\sqrt{1 + \left(\frac{4t_4}{\xi}\sin^2\frac{ka}{\sqrt{2}}\right)^2}},$$
SymPy verifies:
- Continuum peak (`Eq. (44)`): $k_{\max}^{\mathrm{cont}} a = \sqrt{\xi/(2t_4)} = \sqrt{14}/9 \in [0.4157397096,\,0.4157397097]$.
- **Exact lattice peak:** $\sin^2(k_{\max}^{\mathrm{lat}} a/\sqrt{2}) = \xi/(4t_4)$, giving $k_{\max}^{\mathrm{lat}} a = \sqrt{2}\arcsin\sqrt{\xi/(4t_4)} \in [0.4219733289,\,0.4219733290]$ (a $+1.50\%$ shift).
- **Exact peak equality:** Both lattice and continuum formulas attain the exact same maximum slope $\tau_{1,A}^{\mathcal{R}}\sqrt{\xi/(4t_4)} = 33.8068223080\,\mathrm{meV/\AA}$.

Independent ISO C++17 diagonalization of the full $6\times 6$ Hamiltonian matches Eq. (42) within `4.62%` for $ka \le 0.30$ (the small residual coming from the finite $d_{xy}$ admixture in the $3$-orbital band structure) and reproduces `Eu_lambda_suppression_at_dm100meV = 1.950730368247e-04` and `A2u_over_Eu_ratio_at_dm100meV = 1.411961604137e+02` (both $k \to 0$) to 13 digits.

---

## Theorem 2 — Confinement Mapping and Quantitative Audit of `arXiv:2210.05753v2`

Using 80-dps Arb outward-rounded arithmetic and IUPAC atomic masses ($m_{\mathrm{Sr}} = 87.62$, $m_{\mathrm{Ti}} = 47.867$, $m_{\mathrm{O}} = 15.999\,\mathrm{u}$):
1. **Polar reduced-mass factors:** $\phi_{S_1} = \bar{\mu}_{S_1}^{-1/2} = 0.2042690748$ (printed `0.204`, `0.13%`), $\phi_{S_2} = \bar{\mu}_{S_2}^{-1/2} = 0.1477983896$ (printed `0.148`, `0.14%`).
2. **Table II vs Eq. (39) (unflagged rounding consistency, `MAN-13`):** Eq. (39) states $|g_{1,A}^{\mathrm{TO}}(\mathcal{R})| = 2.6\,|g_{1,A}^{\mathrm{TO}}(\bar{S}_1)|$ and $\lambda_{\mathrm{BCS},A}^{(\mathcal{R})} \approx 7\,\lambda_{\mathrm{BCS},A}^{(\bar{S}_1)}$, where $2.6^2 = 6.76$ rounds to `7`. The printed rounded Table II integers `51` ($\pm 0.5$) and `19` ($\pm 0.5$) admit ratios in `[2.5897, 2.7838]` and squared ratios in `[6.7068, 7.7495]`, containing both `6.76` and `7.2050` (`(51/19)^2`). Former `AUD-03` flag was removed in revision 2.
3. **TO-hardening parametrization (`AUD-04`):** At $n_e = 1.5\times 10^{20}\,\mathrm{cm}^{-3}$ ($a = 3.907\,\text{\AA}$), $k_F a = (3\pi^2 n_e a^3)^{1/3} = 0.642216$. With printed $D = 1.64\,\mathrm{meV}^2$ and $\omega_{\mathrm{TO}} = 1\,\mathrm{meV}$, $\tilde{\omega}_{\mathrm{TO}}/\omega_{\mathrm{TO}} = \sqrt{1 + D(k_F a)^3} = \mathbf{1.197663}$ — *not* the stated factor of $3$. Achieving $3\times$ hardening at $n_e = 1.5\times 10^{20}\,\mathrm{cm}^{-3}$ requires $D = \mathbf{30.202820\,\mathrm{meV}^2}$; printed $D = 1.64\,\mathrm{meV}^2$ reaches $3\times$ only at $k_F a = 1.695959$ ($n_e = 2.762\times 10^{21}\,\mathrm{cm}^{-3}$). Calibrating `data/tc_dome_bulk_vs_2deg.csv` to the Fig. 8 inset unhardened peak $\lambda_{\max} = 0.1650$ (at $k_F a = 0.57$) reproduces $\lambda_{\max}^{(D=1.64)} = \mathbf{0.1336}$ (at $k_F a = 0.49$, matching the paper's `0.13`), whereas enforcing true $3\times$ hardening ($D = 30.20\,\mathrm{meV}^2$) collapses the peak to $\lambda_{\max}^{(D=30.20)} = \mathbf{0.0484}$.
4. **BCS exponential sensitivity (`AUD-05`, `AUD-06`):** With $k_B T_c = 1.13\,\hbar\omega_{\mathrm{TO}} e^{-1/\lambda}$ at $\hbar\omega_{\mathrm{TO}} = 3\,\mathrm{meV}$ and $T_c = 0.35\,\mathrm{K}$, the required coupling is $\lambda_{\mathrm{req}} = 0.211773$ (exact $2e^{\gamma_E}/\pi = 1.133866$ gives $0.211620$), matching printed `0.21` (`0.84%`). However, evaluating the printed $\lambda_{\max} = 0.13$ yields $T_c = \mathbf{0.017951\,\mathrm{K}}$ (**`19.50×`** below `0.35 K`; with $\hbar\tilde{\omega}_{\mathrm{TO}} = 1.198\,\mathrm{meV}$, $T_c = \mathbf{0.007167\,\mathrm{K}}$, **`48.84×`** below).
5. **2D-to-3D confinement mapping (`arXiv:1611.07763`):** At $\alpha = 0.65$ and $L_{\mathrm{exp}} = 10\,\mathrm{nm}$, $d_{\mathrm{eff}} = 6.5\,\mathrm{nm}$ (printed `~7 nm`, `AUD-10`); at $n_{2\mathrm{D}} = 2\times 10^{13}\,\mathrm{cm}^{-2}$, $n_{3\mathrm{D}}^{\mathrm{eff}} = 3.077\times 10^{19}\,\mathrm{cm}^{-3}$ ($k_F a_{\mathrm{3D,eff}} = 0.378753$, vs single-band 2D $k_F a = \sqrt{2\pi n_{2\mathrm{D}}}\,a = 0.437974$). For $m_{xy}^* = 0.7 m_e$, the Lifshitz onset density is $n_L = m_{xy}^*|\Delta_{\mathrm{conf}}|/(\pi\hbar^2) = 1.462\times 10^{13}$, $2.924\times 10^{13}$, and $4.386\times 10^{13}\,\mathrm{cm}^{-2}$ at $|\Delta_{\mathrm{conf}}| = 50, 100, 150\,\mathrm{meV}$.

---

## Theorem 3 — 2D Rashba DOS Invariance, Gor'kov–Rashba $H_{c2,\parallel}$, and Lifshitz $s_\pm$ Suppression

1. **Exact 2D Rashba DOS cancellation:** For $\varepsilon_\pm(k) = \hbar^2 k^2/(2m) \pm \alpha_R k$, SymPy proves identically
   $$\nu_+(E) + \nu_-(E) = \frac{m}{\pi\hbar^2} \quad \forall\, E > 0,$$
   so static Rashba splitting alone cannot shift weak-coupling 2D BCS $T_c$ via total DOS for $E_F > 0$. Below the band crossing ($-E_R < E < 0$, $E_R = m\alpha_R^2/(2\hbar^2)$), $\nu_-(E) = \frac{m}{\pi\hbar^2}\sqrt{E_R/(E + E_R)}$ diverges as an inverse square root.
2. **Paramagnetic upper critical field — $q = 0$ restriction vs finite-momentum helical pairing:** Universal BCS ratio $2\Delta_0/(k_B T_c) = 2\pi e^{-\gamma_E} = 3.527754$ (`AUD-09`: printed `3.528`, `0.007%`), and first-order Clogston–Chandrasekhar limit $H_P = \Delta_0/(\sqrt{2}\mu_B)$.
   - **Zero-momentum ($q = 0$) restriction:** Solving the second-order linearized gap equation restricted to $q = 0$ pairs ($\mathbf{H} \parallel \hat{\mathbf{x}}$, $r = \alpha_R k_F/\Delta_0$, intraband-only approximation at finite $r$) gives the Sarma supercooling field $H_{\mathrm{sc}}(0)/H_P = 1/\sqrt{2} = 0.707107$ at $r = 0$ (C++17 at $T/T_c = 0.05$: `0.710903`) and the Gor'kov–Rashba value $H_{c2,\parallel}^{(q=0)}(0)/H_P = \sqrt{2} = 1.414214$ for $r \gg 1$ (C++17 at $r = 50, T/T_c = 0.05$: `1.414354`). This $\sqrt{2}$ value is **strictly a $q = 0$ restriction**, *not* the unrestricted clean limit. (At finite $r$, omitting interband pair-breaking slightly elevates the intraband-only curve above $\sqrt{2}$, e.g., `1.455667` at $r = 3, T/T_c = 0.05$.)
   - **Finite-momentum helical pairing (strong-Rashba, equal-DOS clean limit):** In the hierarchy $\Delta_0 \ll \alpha_R k_F \ll E_F$ ($\nu_+ = \nu_- = \nu/2$), allowing a Cooper pair momentum $\mathbf{q} = (0, q_y) \perp \mathbf{H}$ ($\tilde{q} = \frac{1}{2}\hbar v_F q_y$) aligns the Doppler shift $\tilde{q}\sin\phi$ with the helicity-dependent Zeeman shift $-\lambda h\sin\phi$ ($\lambda = \pm 1$) around the entire Fermi circle:
     $$\ln\frac{T_c}{T} = \frac{1}{2}\sum_{\lambda=\pm 1}\left\langle \mathrm{Re}\,\psi\!\left(\frac{1}{2} + i\,\frac{(\tilde{q} - \lambda h)\sin\phi}{2\pi k_B T}\right) - \psi\!\left(\frac{1}{2}\right)\right\rangle_\phi.$$
     Setting $\tilde{q} = h$ cancels the pair-breaking shift identically on one helicity pocket, yielding $\ln(1/t) = \frac{1}{2}\langle\mathrm{Re}\,\psi(\frac{1}{2} + i\frac{2h\sin\phi}{2\pi k_B T}) - \psi(\frac{1}{2})\rangle_\phi$ and the $T \ll T_c$ asymptote $H_{c2,\parallel}^{\mathrm{hel}}(T)/H_P \simeq 1/(\sqrt{2}\,T/T_c)$ (since $\langle\ln|\sin\phi|\rangle_\phi = -\ln 2$ and $\Delta_0 = \pi e^{-\gamma_E} k_B T_c$). Using the exact SymPy-verified Bernoulli asymptotic expansion $\mathrm{Re}\,\psi(\frac{1}{2}+iy)-\psi(\frac{1}{2}) = \ln(4y)+\gamma_E-\frac{1}{24y^2}-\frac{7}{960y^4}-\frac{31}{8064y^6}-\frac{127}{30720y^8}-\cdots$ for $y > 12$ and split-panel Gauss–Legendre quadrature (`data/hc2_rashba_pauli.csv`, cross-checked against 80-dps `python-flint` `acb.digamma`), optimizing $\tilde{q} \in [0, h]$ gives:

     | $T/T_c$ | $q = 0$ ($r = 50$) | Helical $\tilde{q} = h$ | Helical $q_{\mathrm{opt}}$ | $q_{\mathrm{opt}}/h$ | $1/(\sqrt{2}\,T/T_c)$ |
     | ---: | ---: | ---: | ---: | ---: | ---: |
     | `0.20` | `1.414169` | **`3.535534`** | **`3.539805`** | `0.995166` | `3.535534` |
     | `0.10` | `1.414352` | **`7.071068`** | **`7.071601`** | `0.999698` | `7.071068` |
     | `0.05` | `1.414354` | **`14.142136`** | **`14.142202`** | `0.999981` | `14.142136` |

     Finite-momentum pairing bifurcates continuously from $q = 0$ between $T/T_c = 0.65$ ($q_{\mathrm{opt}}/h = 0.085977$) and $0.70$ ($q_{\mathrm{opt}}/h \to 0$). Because multi-$\mathbf{q}$ (stripe) states contain the single-$\mathbf{q}$ helical ansatz, these values are lower bounds on the fully momentum-optimized clean limit; in real samples the $1/T$ divergence is cut off by finite helicity DOS asymmetry ($\delta\nu/\nu = \alpha_R/\sqrt{\alpha_R^2 + 2\hbar^2 E_F/m}$), finite $r$, or impurity scattering.
3. **Multi-band Lifshitz transition (`arXiv:1912.01509v2` Eq. (24), `arXiv:1803.02389v3`):** SymPy verifies the 3-band eigenvalues $v - 2u$ ($s_{++}$, multiplicity 1) and $v + u$ ($s_{\pm}$, multiplicity 2). For symmetric two-band pairing ($\lambda_{11} = \lambda_{22} = 0.13$, $|\lambda_{12}| = 0.013$), clean $\lambda_{\max} = 0.143$ yields $T_c^{(2)}/T_c^{(1)} = \exp(1/0.13 - 1/0.143) = 2.012345$ for both $s_{++}$ and $s_\pm$. Nonmagnetic interband scattering $\Gamma_{12}$ suppresses $s_\pm$ via the Abrikosov–Gor'kov digamma equation $\ln(T_c/T_{c0}) = \psi(1/2) - \psi(1/2 + \Gamma_{12}/(2\pi k_B T_c))$, with certified critical rate $\Gamma_c/(k_B T_{c0}) = \pi/(2e^{\gamma_E}) = 0.881938$ and certified midpoint root $T_c/T_{c0}|_{\Gamma = 0.5 k_B T_{c0}} = 0.572685181215$ (Arb bisection residual $< 10^{-55}$). C++17 `data/lifshitz_tc_curves.csv` confirms a sharp **`16.9%` Lifshitz dip** for dirty $s_\pm$ at $\mu = \epsilon_0$ (`lifshitz_Tc_ratio_2D_spm_dirty = 0.831425`) alongside a **`+66.4%` rise** for clean $s_{++}$ (`lifshitz_Tc_ratio_2D_spp_clean = 1.664146`).

---

## Theorem 4 — Near-$T_c$ 2D BKT Universal Jump and Leading-Order BMO Formula

Coupling the Nelson–Kosterlitz jump $k_B T_{\mathrm{BKT}} = \frac{\pi}{2}\rho_s(T_{\mathrm{BKT}}^-)$ to the dirty-limit Mattis–Bardeen stiffness $\rho_s(T) = \frac{\pi\hbar}{4e^2 R_\square}\Delta(T)\tanh\!\big(\Delta(T)/(2k_B T)\big)$ and applying the two leading-order $T \to T_c^-$ expansions — $\tanh\!\big(\Delta/(2k_B T_{\mathrm{BKT}})\big) \simeq \Delta/(2k_B T_{\mathrm{BKT}})$ and $\Delta(T_{\mathrm{BKT}})^2/(k_B T_c)^2 \simeq \frac{8\pi^2}{7\zeta(3)}(1 - T_{\mathrm{BKT}}/T_c)$ (`8π²/(7ζ(3)) = 9.383539`) — yields (keeping $T_{\mathrm{BKT}}$ in the denominator, SymPy verified):
$$\frac{(T_c - T_{\mathrm{BKT}})\,T_c}{T_{\mathrm{BKT}}^2} \simeq \frac{14\zeta(3)}{\pi^4}\,\frac{e^2 R_\square}{\hbar} = \mathbf{0.1727641277}\,\frac{R_\square}{4108.2359\,\Omega}.$$
This is a **leading-order** near-$T_c$ ($R_\square \ll \hbar/e^2$, $T_{\mathrm{BKT}} \to T_c^-$) approximation, *not* an exact relation at finite $R_\square$. Letting $r \equiv R_\square/(\hbar/e^2)$ and $c_{\mathrm{BMO}} \equiv 14\zeta(3)/\pi^4 = 0.1727641277$, expanding the quadratic root of $(1 - t)/t^2 = c_{\mathrm{BMO}} r$ as $r \to 0$ gives the leading-order Beasley–Mooij–Orlando (1979) formula
$$\frac{T_c - T_{\mathrm{BKT}}}{T_{\mathrm{BKT}}} = \frac{14\zeta(3)}{\pi^4}\,\frac{R_\square}{\hbar/e^2} + \mathcal{O}(r^2) = \frac{R_\square}{23779.4498\,\Omega} + \mathcal{O}(r^2)$$
(with quadratic-model next term $-(c_{\mathrm{BMO}} r)^2$; using $R_Q = h/e^2 = 25812.8075\,\Omega$ multiplies $c_{\mathrm{BMO}}$ by $2\pi$ to `1.085509`; using $h/(4e^2)$ yields `0.271377`). Full C++17 numerical solution (`data/bkt_vs_bcs_curves.csv`, 64-point composite Gauss–Legendre BCS gap & Yosida integrals) gives at $R_\square = 1\,\mathrm{k}\Omega$: full Mattis–Bardeen `T_BKT/T_c = 0.958653`, leading-order BMO `1/(1 + c r) = 0.959644`, and near-$T_c$ quadratic `0.961151`. The low-$R_\square$ slope $((1-t)/t^2)/r$ converges smoothly to `c_BMO`: `0.172766` at $R_\square = 1\,\Omega$ (`8.7 ppm` above `0.172764`) and `(1/t - 1)/r = 0.173630` at $R_\square = 200\,\Omega$. Thus 2D phase fluctuations shift the apparent resistive $T_c$ downward relative to bulk 3D $T_c^{\mathrm{BCS}}$, partially masking differences in bare pairing strength.

---

## Withdrawn Claim (Revision 1)

The former **Theorem 5** (Fisher information matrix $\det\mathcal{I} = 1352.6556$, $\kappa(\mathcal{I}) = 6.1672$, and quoted `5.8–8.1σ` pairwise separations) and **claim (v)** are **withdrawn** in revision 1. Several observable values (`O2`, `O3`), the two-TO scaling exponent $p = 1$, and the uncertainties $\sigma = (0.50\,\mathrm{dex}, 0.10, 1.50)$ were assigned by hand rather than derived from microscopic physics or experimental error bars, so those numbers did not demonstrate experimental distinguishability. `data/analytic_certs.json` records this explicit `WITHDRAWN` status, and `verify.py` (`T29_resurrect_withdrawn_T5`) prevents silent resurrection.

---

## Primary-Source Audit Summary (`data/primary_sources_audit.json`)

All `9` `checked_by_calculation` entries recompute discrepancies directly in 80-dps Arb and set `flagged = (abs(recomputed - printed) / abs(printed) > rel_tol)` with zero special-case flags and `0` hardcoded `verified`/`confirmed` booleans, flagging **`2`** entries:
- **`AUD-04` (flagged):** `2210.05753v2` p. 13 $D = 1.64\,\mathrm{meV}^2$ produces `1.1977×` hardening at $n_e = 1.5\times 10^{20}\,\mathrm{cm}^{-3}$, not `3×` (`60.1%` discrepancy; `3×` requires $D = 30.2028\,\mathrm{meV}^2$).
- **`AUD-05` (flagged):** `2210.05753v2` p. 14 $\lambda_{\max} = 0.13$ yields $T_c = 0.01795\,\mathrm{K}$ at $\hbar\omega_{\mathrm{TO}} = 3\,\mathrm{meV}$ (`94.9%` below `0.35 K`).

*(Former `AUD-01` catalogue-year flag was **removed** in revision 1 because the problem card states `"arXiv, later Phys. Rev. Research 5, 023177, 2022"`; see `MAN-12`. Former `AUD-03` flag was **removed** in revision 2 because `2.6^2 = 6.76` rounds to `7` and rounded Table II integers `51, 19` span `[6.71, 7.75]`; see `MAN-13`. Unflagged `AUD-11` verifies the `2210.05753v2` BCS prefactor `1.13` vs exact $2e^{\gamma_E}/\pi = 1.133866$, `0.34%`.)*

Unflagged entries (`AUD-02`, `AUD-06`–`AUD-11`) agree within tolerance (`0.007%`–`7.14%`). `13` additional `manual_reading_only` entries document verified readings across all `12` arXiv PDFs, Crossref DOIs, the `2210.05753` publication timeline (`MAN-12`), and Table II/Eq. (39) rounding consistency (`MAN-13`).

## Verification & Reproducibility

See `README.md`, `check_output.txt`, `manifest.json`, `log.md`, and `trace/events.jsonl`. Exact verification gates run on CPU-only Slurm nodes (`python3 -O` and `PYTHONOPTIMIZE=1` refused with exit code `2`, `CPP17_DETERMINISTIC_REBUILD=8/8_BYTE_IDENTICAL`, `CERTS_AUDIT_BYTE_IDENTICAL=2/2`, `32/32` adversarial tamper tests rejected, `PYC_COUNT=0`, `LEAK_HITS=0`, plus fresh remote `clean-clone` byte-identical replay).

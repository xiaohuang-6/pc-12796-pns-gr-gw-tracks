# Certified Analytical & Numerical Partial Result for PC-12796 (Revision 1)

**Problem:** `PC-012796` — *Full general-relativistic gravitational-wave frequency tracks of proto-neutron stars in 3D explosions*.

**Scope:** This work is a **partial result**. Determining the exact time-evolving high-frequency gravitational-wave (GW) band for three-dimensional neutrino-driven supernova explosions over several seconds post-bounce in **full dynamical-spacetime general relativity (BSSN/Z4c)** coupled to realistic multi-energy neutrino transport—and matching those runs against identical effective-potential 3D twins—remains **open** and requires multi-million-GPU-hour 3D simulations (for instance with GPU-accelerated frameworks such as ANRe-M1, `arXiv:2608.26681v1`). Here we prove five certified analytical/numerical theorems, verify the exact linearized Einstein–fluid pulsation equations to `< 1e-26`, cross-check them against an independent zero-dependency ISO C++17 QNM solver, and dynamically audit 27 primary-source arXiv PDFs (including visually verified sign discrepancies in Table 1 of `arXiv:2607.22909v1`).

> **Revision 1 corrections (addressing `pc-intake:revision-1`):**
> 1. **Effective-potential definition & headline bias:** Marek et al. (2006) (`astro-ph/0502161`, Eqs. 6–7) define $\Phi_{\mathrm{eff}} = \Phi - \bar{\Phi} + \bar{\Phi}_{\mathrm{TOV}}$, replacing **only** the angle-averaged ($\ell = 0$) part while **retaining the $\ell = 2$ Newtonian Poisson potential perturbation $\delta\Phi$**. The primary `Case A` comparison below now **retains $\delta\Phi_{\ell=2}$** and uses unmodified Newtonian hydrodynamics (rest-mass inertia $\rho_b$, $g_{\mathrm{eff}} = d\Phi_{\mathrm{TOV}}/dr = \frac{\varepsilon+p}{\rho_b} g_{\mathrm{GR}}$, $c_{s,N}^2 = \Gamma p/\rho_b$, Poisson source $4\pi\delta\rho_b$), unredshifted. Setting $\delta\Phi_{\ell=2} = 0$ is demoted strictly to a clearly labeled **synthetic Cowling-like ablation** that does **not** describe Marek et al. (2006) codes, and the Revision-0 $\delta\Phi=0$ headline bias figure is retracted.
> 2. **Removal of unsourced time-dependent sequence:** Because Revision 0 typed in `(t_pb, Gamma_eff, R)` values without a cited simulation profile table, **all** `t_pb` windows, GW-cycle phase-drift counts, and track-based detectability claims have been **retracted**. Part C is replaced by a strictly **static, time-independent parametric $(\Gamma, R_{\mathrm{GR}})$ benchmark grid** at reference baryonic mass $M_b = 1.55\,M_\odot$ (`is_time_dependent: false`), and Theorem 5 retains only closed-form parametric scaling laws plus the read-only legacy TOV archive audit.

---

## 0. Certified Linearized Einstein & Cowling Equations (`src/certify_ld85_equations.py`)

We work in geometric units ($G = c = 1$) with a static spherically symmetric background metric

$$ds^2 = -e^{\nu(r)}\,dt^2 + e^{\lambda(r)}\,dr^2 + r^2(d\theta^2 + \sin^2\theta\,d\phi^2), \qquad e^{-\lambda} = 1 - \frac{2m(r)}{r},$$

and polar (even-parity) metric and fluid perturbations with harmonic dependence $Y = P_\ell(\cos\theta)$, $T = e^{i\omega t}$:

$$g_{tt} = -e^\nu(1 + \varepsilon H_0 Y T), \quad g_{tr} = \varepsilon i\omega H_1 Y T, \quad g_{rr} = e^\lambda(1 - \varepsilon H_0 Y T), \quad g_{\theta\theta} = r^2(1 + \varepsilon K Y T),$$

$$\xi^r = \varepsilon \frac{W}{r^2\sqrt{B}} Y T, \quad \xi^\theta = -\varepsilon \frac{V}{r^2} \frac{dY}{d\theta} T, \quad \Delta p = -\frac{X}{\sqrt{A}},$$

where $A = e^\nu$, $B = e^\lambda$, and $A_{\mathrm{Schw}} = \rho'/(\rho+p) - p'/(\Gamma_1 p)$ is the Schwarzschild discriminant. Using exact 60-dps dual numbers ($a + \varepsilon b$, $\varepsilon^2 = 0$), every component of the linearized Einstein equations $\delta G_{\mu\nu} = 8\pi \delta T_{\mu\nu}$ (`E02`, `E01`, `E12`, `E11`, `Ean`), covariant conservation (`div0`, `div1`, `div2`), and the relativistic Cowling reduction ($H_0 = H_1 = K = 0$) is verified at two independent test points:

- **Point A ($\ell = 2$, $A_{\mathrm{Schw}} = 0$):** max Einstein/conservation residual `3.203e-27`; max Cowling residual `1.256e-36`.
- **Point B ($\ell = 3$, $A_{\mathrm{Schw}} = 0.03$):** max Einstein/conservation residual `7.550e-27`; max Cowling residual `9.408e-37`.

The interior-to-exterior matching at $r = R$ (free surface $X(R) = 0$) uses the exact arbitrary-$\ell$ Zerilli transformation (Theorem 4).

---

## Theorem 1 — Hydrostatic & Metric Anatomy of Angle-Averaged ($\ell=0$) Effective-Potential Corrections (`src/prove_theorem_1.py`)

In Marek et al. (2006) (`astro-ph/0502161`, Eqs. 2, 4, 5, 6, 7, 11), the multi-dimensional effective potential is

$$\Phi(r,\theta,\varphi) = -\int_V \mathrm{d}r'\,\mathrm{d}\theta'\,\mathrm{d}\varphi'\, r'^2\sin\theta'\,\frac{\rho_b}{|\mathbf{r}-\mathbf{r}'|}, \qquad \Phi_{\mathrm{eff}} = \Phi - \bar{\Phi} + \bar{\Phi}_{\mathrm{TOV}},$$

so "monopole" refers solely to replacing the angle-averaged ($\ell = 0$) spherical background $\bar{\Phi}$ with $\bar{\Phi}_{\mathrm{TOV}}$; the non-spherical $\ell \ge 1$ Newtonian Poisson perturbation $\delta\Phi = \Phi - \bar{\Phi}$ is **retained**. In the static, neutrino-less limit ($v = 0$, $E = F = p_\nu = 0$), Eq. (2) gives

$$\frac{d\Phi_{\mathrm{TOV}}}{dr} = \frac{m_{\mathrm{eff}} + 4\pi r^3 p}{r^2\Gamma^2}\left(\frac{\varepsilon + p}{\rho_b}\right), \qquad \Gamma = \sqrt{1 - \frac{2m_{\mathrm{eff}}}{r}},$$

where $\varepsilon = \rho_b + e_{\mathrm{int}}$, $dm_{\mathrm{TOV}}/dr = 4\pi r^2\varepsilon$ for `TOV_POT` (Case R, Eq. 4), and $d\widetilde{m}_{\mathrm{TOV}}/dr = 4\pi r^2\Gamma\varepsilon$ for `Case A` (Eq. 11).

For the exact incompressible Schwarzschild interior sphere of compactness $\mathcal{C} = M/R$:

$$\alpha(r) = e^{\nu/2} = \frac{3}{2}\sqrt{1 - 2\mathcal{C}} - \frac{1}{2}\sqrt{1 - 2\mathcal{C}(r/R)^2}, \qquad \frac{p(r)}{\rho} = \frac{\sqrt{1-2\mathcal{C}(r/R)^2}-\sqrt{1-2\mathcal{C}}}{3\sqrt{1-2\mathcal{C}}-\sqrt{1-2\mathcal{C}(r/R)^2}}.$$

SymPy verifies TOV and $\nu'$ residuals identically equal to `0`, Buchdahl blowup at $\mathcal{C} = 4/9$ (80-dps Arb denominator error `< 1e-78`), proper-to-areal radius $R_p/R = \arcsin\sqrt{2\mathcal{C}}/\sqrt{2\mathcal{C}} = 1 + \frac{1}{3}\mathcal{C} + \frac{3}{10}\mathcal{C}^2 + \frac{5}{14}\mathcal{C}^3 + \frac{35}{72}\mathcal{C}^4 + \mathcal{O}(\mathcal{C}^5)$, and proper-to-gravitational mass $M_p/M = 1 + \frac{3}{5}\mathcal{C} + \frac{9}{14}\mathcal{C}^2 + \frac{5}{6}\mathcal{C}^3 + \frac{105}{88}\mathcal{C}^4 + \mathcal{O}(\mathcal{C}^5)$.

**Leading-order `Case A` cancellation theorem:** In Euclidean Newtonian-hydrodynamics codes, the conserved baryon mass is $M_b = \int 4\pi r^2 \rho_b\,dr$ (omitting $\Gamma^{-1}$). In `TOV_POT` ($\Gamma = 1$ in the mass integrand), $m_{\mathrm{TOV}}/M_b$ lacks the $-\frac{3}{5}\mathcal{C}$ gravitational-binding reduction, over-binding stars at $\mathcal{O}(\mathcal{C})$. Adding $\Gamma = \sqrt{1 - 2m_{\mathrm{eff}}/r}$ inside the integrand (`Case A`, Eq. 11) yields:

$$\frac{m_{\mathrm{Case\,A}}}{M_0} - \frac{M_{\mathrm{GR}}}{M_b^{\mathrm{GR}}} = 0\cdot\mathcal{C}^0 + 0\cdot\mathcal{C}^1 + \frac{12}{175}\mathcal{C}^2 + \mathcal{O}(\mathcal{C}^3).$$

At $\mathcal{C} = 0.20$, the residual is only $+0.27\%$, versus $-12\%$ for `TOV_POT`. Consistent with this theorem, our ISO C++17 solver on $\Gamma = 2, K = 100$ gives:

- Full GR: $M_{b,\max} = 1.7985\,M_\odot$ ($\rho_{b,c} = 3.138\times 10^{-3}$).
- `Case A`: $M_{b,\max} = 1.8052\,M_\odot$ (**`1.0037x`**, $+0.37\%$).
- `TOV_POT`: $M_{b,\max} = 1.4519\,M_\odot$ (**`0.8072x`**, $-19.28\%$).

---

## Theorem 2 — Kelvin Ratio, Rayleigh–Ritz Bound, and Marek et al. (2006) Eqs. (6)–(7) `Case A` Decomposition (`src/prove_theorem_2.py`)

For an incompressible uniform-density self-gravitating sphere of arbitrary multipole $\ell \ge 2$:

$$\frac{\omega_{\ell,\mathrm{full}}^2}{GM/R^3} = \frac{2\ell(\ell-1)}{2\ell+1}, \qquad \frac{\omega_{\ell,\mathrm{Cow}}^2}{GM/R^3} = \ell, \qquad \frac{\omega_{\ell,\mathrm{Cow}}}{\omega_{\ell,\mathrm{full}}} = \sqrt{\frac{2\ell+1}{2(\ell-1)}} = 1 + \frac{3}{4\ell} + \mathcal{O}(\ell^{-2}).$$

At $\ell = 2$ this equals $\sqrt{5/2} \approx 1.581139$ ($+58.11\%$), and at $\ell = 3$ it equals $\sqrt{7/4} \approx 1.322876$ ($+32.29\%$). By Poisson's equation $\nabla^2\delta\Phi = 4\pi G\delta\rho_b$ and integration by parts, the Rayleigh–Ritz shift from retaining gravitational-potential perturbations is strictly negative:

$$\delta(\omega^2) = \frac{\int \delta\Phi\,\delta\rho_b^*\,dV}{\int \rho_b|\boldsymbol{\xi}|^2\,dV} = -\frac{1}{4\pi G}\frac{\int |\nabla\delta\Phi|^2\,dV}{\int \rho_b|\boldsymbol{\xi}|^2\,dV} < 0.$$

Across our Newtonian polytropic index sweep ($\Gamma = 4/3 \to 10$), the Cowling overestimation rises monotonically from $+4.58\%$ ($n=3$) through $+18.99\%$ ($n=2$), $+27.03\%$ ($n=1.5$), $+34.94\%$ ($n=1$) to $+53.70\%$ ($n=0.11$), bounded above by $\sqrt{5/2}$.

**Linearized Newtonian hydrodynamics on `Case A` (`astro-ph/0502161` Eqs. 6–7, 11):** Because Marek et al. (2006) leave Newtonian hydrodynamics unmodified and replace only the angle-averaged potential $\bar{\Phi} \to \bar{\Phi}_{\mathrm{TOV}}$, linear $\ell = 2$ perturbations satisfy $\delta\bar{\Phi} = \delta\bar{\Phi}_{\mathrm{TOV}} = 0$, leaving $\delta\Phi_{\mathrm{eff}} = \delta\Phi \neq 0$ governed by the Newtonian Poisson equation $\nabla^2\delta\Phi = 4\pi\delta\rho_b$. With rest-mass inertia $\rho_b$, $g_{\mathrm{eff}} = d\Phi_{\mathrm{TOV}}/dr = \frac{\varepsilon+p}{\rho_b} g_{\mathrm{GR}}$, and barotropic sound speed $c_{s,N}^2 = \Gamma p/\rho_b = \frac{\varepsilon+p}{\rho_b} c_{s,\mathrm{rel}}^2$, SymPy verifies the exact barotropic Euler cancellation $\rho_b'\chi_N + \delta\rho_b\,g_{\mathrm{eff}} = 0$ (and likewise $(\varepsilon'+p')\chi + (\delta\varepsilon+\delta p)g_{\mathrm{GR}} = 0$ for the secondary enthalpy-inertia diagnostic `CA_enth`).

**Contrast with `GRm` in CoCoNuT-FMT (`arXiv:2509.19724`):** It is critical not to conflate Marek et al.'s Newtonian-hydro $\Phi_{\mathrm{eff}}$ (which retains $\delta\Phi_{\ell=2}$ and lacks a lapse $\alpha$ and relativistic inertia) with CoCoNuT-FMT's `GRm` model (which uses a relativistic CFC background containing $\alpha, \phi, h$ and removes the non-spherical metric potential, producing Cowling-like behavior).

**Is a lapse factor justified for raw simulation waveforms?** **No.** Newtonian-hydrodynamics effective-potential codes (e.g. Prometheus-Vertex, Chimera, Flash-X, Fornax) evolve in global coordinate time $t$ with no lapse factor $\alpha$ in $\partial_t\mathbf{v}$ and no gravitational redshift in quadrupole wave extraction ($h_{ij} \propto \ddot{Q}_{ij}(t)$), so their raw GW waveforms are **unredshifted**. Moreover, the diagnostic GR-analog lapse varies strongly from center to surface (e.g., at $\Gamma=2, K=100, \rho_{b,c}=1.2\times 10^{-3}$, $\alpha_{\mathrm{CA},c}=0.688 < \langle\alpha_{\mathrm{CA}}\rangle_{M_b}=0.770 < \alpha_{\mathrm{CA},s}=0.856$), so no single constant lapse applies uniquely to global $f$-modes. We therefore report $\alpha_{\mathrm{CA},m\_\mathrm{avg}}$ **strictly as a post-hoc analytical diagnostic** to separate omitted time dilation from spatial/inertia/perturbation errors.

**Exact multiplicative decomposition:** Across all 22 static benchmark models (10 in $\Gamma=2, K=100$; 12 in the time-independent parametric $M_b=1.55\,M_\odot$ grid),

$$\frac{f_{\mathrm{CA,Nhydro}}}{f_{\mathrm{GR}}} = \underbrace{\frac{f_{\mathrm{CA,Nhydro}}}{f_{\mathrm{CA,enth}}}}_{\text{rest-mass }\rho_b\text{ vs }\varepsilon+p} \cdot \underbrace{\frac{f_{\mathrm{CA,enth}}^{\mathrm{diag}}}{f_{\mathrm{GR}}}}_{\text{bg + }\delta\Phi\text{ vs GR metric}} \cdot \underbrace{\frac{1}{\langle e^{\nu/2}\rangle_{\mathrm{CA}}}}_{\text{omitted lapse proxy}}$$

holds to max relative error **`4.99e-15`**:

- **Standard static $\Gamma = 2, K = 100$ benchmark sweep** ($\mathcal{C}_{\mathrm{GR}} \in [0.0277, 0.2328]$, 10 models; pre-turning-point segment $\rho_{b,c}\le 3.0\times 10^{-3}$ spans $\mathcal{C}_{\mathrm{GR}}\in[0.0277, 0.2107]$):
  - **Primary `CA_Nhydro` ($\delta\Phi_{\ell=2}$ kept, rest-mass inertia/Poisson, unredshifted):** **`+4.62%` to `+43.05%`** (full-sweep mean **`+23.04%`**; pre-peak mean `+24.93%`; post-peak models at $\mathcal{C}=0.225, 0.233$ drop to `+24.21%` and `+6.76%` as `Case A` swells by $+22.8\%$ and $+33.1\%$).
  - Secondary `CA_enth` (enthalpy inertia/Poisson, unredshifted): `+2.31%` to `+36.95%` (rest-mass vs enthalpy factor `1.0073x` to `1.0458x`).
  - Post-hoc diagnostic `CA_Nhydro_lapse_diag` (not raw sim output): `-8.78%` to `+0.28%` pre-peak (mean `-2.28%`; `-19.21%` and `-28.13%` post-peak).
  - Post-hoc diagnostic `CA_enth_lapse_diag`: `-12.78%` to `-0.50%` pre-peak (`-22.69%`, `-31.12%` post-peak).
  - Synthetic $\delta\Phi_{\ell=2}=0$ ablation `CA_Nhydro_no_dPhi_ablation` (**not** Marek+2006 codes): `+21.55%` to `+61.93%` (`1.1227x` to `1.3144x` above `CA_Nhydro`, confirming Rayleigh–Ritz).
  - Relativistic Cowling (`f_Cow`): `+9.28%` ($\mathcal{C}=0.233$) to `+31.92%` ($\mathcal{C}=0.028$), mean `+19.27%`.
  - Pure Newtonian (`f_N_full`): `-56.36%` to `-5.43%`.
- **Static time-independent parametric $(\Gamma, R_{\mathrm{GR}})$ grid at $M_b = 1.55\,M_\odot$** (`is_time_dependent: false`, NO `t_pb`; $\Gamma\in\{1.75, 2.0, 2.25, 2.5\}\times R_{\mathrm{GR}}\in\{30, 20, 15\}\,\mathrm{km}$, $\mathcal{C}_{\mathrm{GR}}\in[0.0732, 0.1444]$):
  - **Primary `CA_Nhydro` (unredshifted):** **`+12.68%` to `+28.65%`** (mean **`+20.08%`**).
  - Secondary `CA_enth` (unredshifted): `+10.76%` to `+24.61%` (mean `+17.17%`; rest-mass boost `1.0129x` to `1.0390x`).
  - Post-hoc diagnostic `CA_Nhydro_lapse_diag`: `-8.15%` to `+1.00%` (mean `-0.76%`).
  - Synthetic $\delta\Phi_{\ell=2}=0$ ablation `CA_Nhydro_no_dPhi_ablation`: `+36.52%` to `+59.06%` (`1.1304x` to `1.3177x` above `CA_Nhydro`).
  - Relativistic Cowling (`f_Cow`): `+13.17%` to `+32.92%` (mean `+24.26%`).
  - Pure Newtonian (`f_N_full`): `-51.07%` to `-7.71%`.

Thus, for global $f$-modes on these static polytropes, the large positive bias of unredshifted `Case A` Newtonian-hydrodynamics (`+4.6%` to `+43.1%` on $\Gamma=2, K=100$; `+12.7%` to `+28.7%` on the $M_b=1.55\,M_\odot$ grid) is driven primarily by **omitted gravitational redshift/time dilation ($\alpha^{-1}$)** plus a modest `+0.7%` to `+4.6%` boost from rest-mass rather than enthalpy inertia—**not** by dropping $\delta\Phi_{\ell=2}$.

An independent pure-Python RK4 TOV + Cowling solver matches the C++17 solver at $\Gamma = 2, K = 100, \rho_{b,c} = 3\times 10^{-3}, N = 400$ to relative error `4.61e-8` ($M$), `1.11e-5` ($R$), and `4.72e-7` ($f_{\mathrm{Cow}}$). Over $8\times$ grid refinement ($N = 200 \to 1600$), $f_{\mathrm{GR}}$ drifts by `0.021%` (`2304.88 -> 2304.39 Hz`) and $\tau_{\mathrm{GW}}$ by `0.081%` (`136.88 -> 136.99 ms`). For $\ell = 3$ vs $\ell = 2$ at the same model, Cowling bias halves (`+6.01%` vs `+12.14%`) while $\tau_{\mathrm{GW}}$ grows from `136.9 ms` to `13.54 s`.

---

## Theorem 3 — GR Brunt–Väisälä Scaling & Avoided Crossing (`src/prove_theorem_3.py`)

In isotropic Schwarzschild coordinates, $r = r_{\mathrm{iso}}(1+u)^2$ with $u = M/(2r_{\mathrm{iso}})$, $\alpha = (1-u)/(1+u)$, $\phi = 1+u$, and $\mathcal{C} = 2u/(1+u)^2$, satisfying $\alpha^2 = 1 - 2\mathcal{C}$ identically. The kinematic factor in Müller, Janka & Marek (2013) (`arXiv:1210.6984`) Eq. (14) expands as:

$$\sqrt{\alpha\,\phi^{-4}} = 1 - \frac{3}{2}\mathcal{C} + \mathcal{O}(\mathcal{C}^2),$$

matching Eq. (16)'s $(1 - \mathcal{C})^{3/2}$ through $\mathcal{O}(\mathcal{C}^1)$ and giving inverse overestimation $+22.28\%$ at $\mathcal{C} = 0.12$ — closely aligned with the MJM (2013) p. 10 models `M15` ($1100\,\mathrm{Hz}$, $+19.57\%$ vs `G15` $920\,\mathrm{Hz}$) and `N15` ($510\,\mathrm{Hz}$, $-44.57\%$). Note that `M15` used Marek et al. (2006) Eqs. (6)–(7) (retaining $\delta\Phi_{\ell=2}$); its `+19.57%` shift originates from omitted relativistic kinematics ($\alpha h^{-1}\phi^{-4}$) in buoyancy/$g$-mode frequencies, not from setting $\delta\Phi_{\ell=2} = 0$.

For the $2\times 2$ $g_1 \leftrightarrow f$ avoided crossing (`arXiv:2008.00419`), eigenvalues are $\frac{f_f+f_g}{2} \pm \frac{1}{2}\sqrt{(f_f-f_g)^2 + 4V^2}$, minimum gap $2|V|$, epoch shift $\Delta t_{\mathrm{ac}} = -\Delta f_{\mathrm{bias}}/(\dot f_f - \dot f_g)$ ($53.6\,\mathrm{ms}$ for a $150\,\mathrm{Hz}$ bias at $2.8\,\mathrm{kHz/s}$ relative slope), and Landau–Zener diabatic probability $P_{\mathrm{LZ}} = \exp(-4\pi^2 V^2 / |\dot f_f - \dot f_g|)$.

---

## Theorem 4 — Arbitrary-$\ell$ Zerilli Equivalence, Universal Relations & Sign-Flip Audit (`src/prove_theorem_4.py`)

SymPy verifies for **arbitrary symbolic $\ell$**, $r$, $M$, and $\omega$ that the vacuum Detweiler–Lindblom (1985) polar equations transform identically (`residual = 0`) via

$$K_{\mathrm{DL}} = \frac{n(n+1)r^2 + 3nMr + 6M^2}{r^2(nr + 3M)}Z + \frac{dZ}{dr_*}, \qquad H_1^{\mathrm{DL}} = \frac{nr^2 - 3nMr - 3M^2}{(r-2M)(nr+3M)}Z + \frac{r^2}{r-2M}\frac{dZ}{dr_*}$$

($n = (\ell-1)(\ell+2)/2$) into the Zerilli equation $d^2 Z/dr_*^2 + (\omega^2 - V_Z(r))Z = 0$, with exact algebraic constraint

$$(3M + nr) H_0 = \left(nr - \frac{\omega^2 r^3}{1-2M/r} - \frac{M(3M-r)}{r-2M}\right) K_{\mathrm{DL}} - \left(\frac{(n+1)M}{r} - \omega^2 r^2\right) H_1^{\mathrm{DL}}.$$

The published universal relations of `arXiv:2110.03131v1` Eqs. (3)–(5) and `arXiv:2509.19724v1` Eqs. (1) & (3) are benchmarked across our static time-independent parametric $(\Gamma, R_{\mathrm{GR}})$ grid at $M_b = 1.55\,M_\odot$ (`static_grid_comparison` in `data/results_t4.json`). Visually inspecting rendered PNG pages of `arXiv:2607.22909v1` (p. 3) and `arXiv:2110.03131v1` (pp. 5–6) surfaces two typesetting sign flips in `arXiv:2607.22909v1` Table 1:
1. Row 3 (`Sotani et al. 2019`): printed $c_4 = -13.7809$ vs $+13.7809$ in `arXiv:2110.03131` Eq. (4). At $x = 0.30$, this flips $f$ from `+1.398451 kHz` to `-1.082111 kHz` ($\Delta = 2.480562\,\mathrm{kHz}$).
2. Row 5 (`Sotani et al. 2021` surface gravity): printed $c_4 = +0.0600$ vs $-0.0600$ in `arXiv:2110.03131` Eq. (5). At $\bar{x}_3 = 3.50$, this shifts $f$ by `+1.470000 kHz`.

Note: `arXiv:2607.22909v1`'s prose places the Sotani & Sumiyoshi (2019) curve close to the simulation track around 300–370 ms, indicating their plotting code likely used the original positive sign; both discrepancies are therefore documented strictly as Table 1 typesetting sign flips.

For any fractional frequency bias $\epsilon_f = (f_{\mathrm{approx}} - f_{\mathrm{GR}})/f_{\mathrm{GR}}$, inferred mean density scales as $\delta\bar{\rho}/\bar{\rho} = 2\epsilon_f + \epsilon_f^2$, radius at fixed mass as $(1+\epsilon_f)^{-2/3}-1$, and compactness at fixed mass as $(1+\epsilon_f)^{2/3}-1$ (e.g., $\epsilon_f = +20\%$ implies $+44.0\%$ error in $\bar{\rho}$ and $-11.4\%$ in $R$).

---

## Theorem 5 — Closed-Form Parametric Scaling Laws & Legacy Archive Audit (`src/prove_theorem_5.py`)

All time-dependent post-bounce windows, GW-cycle phase-drift counts, and track-based detectability claims from Revision 0 are **retracted** (`is_simulation_detectability_claim: false`). Only exact closed-form parametric identities for an idealized constant-frequency sinusoid with user-supplied $(f_0, T, \mathrm{SNR}, \epsilon_f)$ remain:

- **1-radian decoherence time:** $T_{1\,\mathrm{rad}} = 1/(2\pi f_0 |\epsilon_f|)$ (e.g., $6.366\,\mathrm{ms}$ at $|\epsilon_f| = 0.025$ down to $0.531\,\mathrm{ms}$ at $|\epsilon_f| = 0.30$, per $f_0 = 1\,\mathrm{kHz}$).
- **Cramér–Rao frequency uncertainty & bias scaling:** $\sigma_f = \sqrt{3}/(\pi\,\mathrm{SNR}\,T)$ and $|\Delta f_{\mathrm{bias}}|/\sigma_f = |\epsilon_f|\pi\,\mathrm{SNR}\,f_0 T/\sqrt{3}$. At unit reference inputs ($\mathrm{SNR}=1$, $T=1\,\mathrm{s}$, $f_0=1\,\mathrm{kHz}$), $\sigma_f = 0.551329\,\mathrm{Hz}$ and $|\Delta f_{\mathrm{bias}}|/\sigma_f = 1813.80\,|\epsilon_f|$.

Read-only inspection of the prior exploratory 32,768-row barotropic TOV archive (`data/legacy_archive_summary.json`) records five limitations explaining why it is **not** used as primary GR QNM evidence: (1) `DeltaE = 0` hardcoded across all rows; (2) unphysically stiff EOS (median $M_{\max} = 3.419\text{–}3.487\,M_\odot$); (3) `R_Newton_same_Pc` evaluated at fixed $P_c$ rather than fixed $M_b$; (4) Newtonian Kepler proxy `f_dyn_Hz` omitting GR QNMs, metric perturbations, and lapse redshift; and (5) 2nd-order midpoint integrator with $R_{1.4} = 15.25\text{–}19.09\,\mathrm{km}$ (grid-halving median ratio `2.34x`).

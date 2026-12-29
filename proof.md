# Certified Analytical & Numerical Partial Result for PC-12796

**Problem:** `PC-012796` — *Full general-relativistic gravitational-wave frequency tracks of proto-neutron stars in 3D explosions*.

**Scope:** This work is a **partial result**. Determining the exact time-evolving high-frequency gravitational-wave (GW) band for three-dimensional neutrino-driven supernova explosions over several seconds post-bounce in **full dynamical-spacetime general relativity (BSSN/Z4c)** coupled to realistic multi-energy neutrino transport—and matching those runs against identical effective-potential 3D twins—remains **open** and requires multi-million-GPU-hour 3D simulations (for instance with GPU-accelerated frameworks such as ANRe-M1, `arXiv:2608.26681v1`). Here we prove five certified analytical/numerical theorems, verify the exact linearized Einstein–fluid pulsation equations to `< 1e-26`, cross-check them against an independent zero-dependency ISO C++17 QNM solver, and dynamically audit 27 primary-source arXiv PDFs (including visually verified sign discrepancies in Table 1 of `arXiv:2607.22909v1`).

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

## Theorem 1 — Hydrostatic & Metric Anatomy of `Case A`, `TOV_POT`, and Full GR (`src/prove_theorem_1.py`)

For the exact incompressible Schwarzschild interior sphere of compactness $\mathcal{C} = M/R$:

$$\alpha(r) = e^{\nu/2} = \frac{3}{2}\sqrt{1 - 2\mathcal{C}} - \frac{1}{2}\sqrt{1 - 2\mathcal{C}(r/R)^2}, \qquad \frac{p(r)}{\rho} = \frac{\sqrt{1-2\mathcal{C}(r/R)^2}-\sqrt{1-2\mathcal{C}}}{3\sqrt{1-2\mathcal{C}}-\sqrt{1-2\mathcal{C}(r/R)^2}}.$$

SymPy verifies TOV and $\nu'$ residuals identically equal to `0`, Buchdahl blowup at $\mathcal{C} = 4/9$ (80-dps Arb denominator error `< 1e-78`), proper-to-areal radius $R_p/R = \arcsin\sqrt{2\mathcal{C}}/\sqrt{2\mathcal{C}} = 1 + \frac{1}{3}\mathcal{C} + \frac{3}{10}\mathcal{C}^2 + \frac{5}{14}\mathcal{C}^3 + \frac{35}{72}\mathcal{C}^4 + \mathcal{O}(\mathcal{C}^5)$, and proper-to-gravitational mass $M_p/M = 1 + \frac{3}{5}\mathcal{C} + \frac{9}{14}\mathcal{C}^2 + \frac{5}{6}\mathcal{C}^3 + \frac{105}{88}\mathcal{C}^4 + \mathcal{O}(\mathcal{C}^5)$.

**Leading-order `Case A` cancellation theorem:** In static Euclidean-hydrodynamics effective-potential codes, the conserved baryon mass is $M_b = \int 4\pi r^2 n\,dr$ (omitting $\Gamma^{-1} = (1 - 2m/r)^{-1/2}$). In the Rampp & Janka (2002) `TOV_POT` prescription ($\Gamma = 1$ in the $m_{\mathrm{TOV}}$ integrand), the mass-to-baryon-mass ratio lacks the $-\frac{3}{5}\mathcal{C}$ gravitational-binding reduction, over-binding stars at $\mathcal{O}(\mathcal{C})$. Adding $\Gamma = \sqrt{1 - 2m_{\mathrm{eff}}/r}$ inside the integrand (`Case A`, Marek et al. 2006) yields:

$$\frac{m_{\mathrm{Case\,A}}}{M_0} - \frac{M_{\mathrm{GR}}}{M_b^{\mathrm{GR}}} = 0\cdot\mathcal{C}^0 + 0\cdot\mathcal{C}^1 + \frac{12}{175}\mathcal{C}^2 + \mathcal{O}(\mathcal{C}^3).$$

At $\mathcal{C} = 0.20$, the residual is only $+0.27\%$, versus $-12\%$ for `TOV_POT`. Consistent with this theorem, our ISO C++17 solver on $\Gamma = 2, K = 100$ gives:

- Full GR: $M_{b,\max} = 1.7985\,M_\odot$ ($\rho_{b,c} = 3.138\times 10^{-3}$).
- `Case A`: $M_{b,\max} = 1.8052\,M_\odot$ (**`1.0037x`**, $+0.37\%$).
- `TOV_POT`: $M_{b,\max} = 1.4519\,M_\odot$ (**`0.8072x`**, $-19.28\%$).

---

## Theorem 2 — Cowling Variational Bound, Kelvin Ratio, and Three-Way Bias Decomposition (`src/prove_theorem_2.py`)

For an incompressible uniform-density self-gravitating sphere of arbitrary multipole $\ell \ge 2$:

$$\frac{\omega_{\ell,\mathrm{full}}^2}{GM/R^3} = \frac{2\ell(\ell-1)}{2\ell+1}, \qquad \frac{\omega_{\ell,\mathrm{Cow}}^2}{GM/R^3} = \ell, \qquad \frac{\omega_{\ell,\mathrm{Cow}}}{\omega_{\ell,\mathrm{full}}} = \sqrt{\frac{2\ell+1}{2(\ell-1)}} = 1 + \frac{3}{4\ell} + \mathcal{O}(\ell^{-2}).$$

At $\ell = 2$ this equals $\sqrt{5/2} \approx 1.581139$ ($+58.11\%$), and at $\ell = 3$ it equals $\sqrt{7/4} \approx 1.322876$ ($+32.29\%$). More generally, by Poisson's equation $\nabla^2\delta\Phi = 4\pi G\delta\rho$ and integration by parts, the Rayleigh–Ritz shift from restoring gravitational-potential perturbations is strictly negative:

$$\delta(\omega^2) = \frac{\int \delta\Phi\,\delta\rho^*\,dV}{\int \rho|\boldsymbol{\xi}|^2\,dV} = -\frac{1}{4\pi G}\frac{\int |\nabla\delta\Phi|^2\,dV}{\int \rho|\boldsymbol{\xi}|^2\,dV} < 0.$$

Thus any monopole ($\ell = 0$) effective potential sets $\delta\Phi_{\ell=2} \equiv 0$ and behaves structurally like a Cowling approximation for the $\ell = 2$ restoring force. Across our polytropic index sweep ($\Gamma = 4/3 \to 10$), the Newtonian Cowling overestimation rises monotonically from $+4.58\%$ ($n=3$) through $+18.99\%$ ($n=2$), $+27.03\%$ ($n=1.5$), $+34.94\%$ ($n=1$) to $+53.70\%$ ($n=0.11$), bounded above by $\sqrt{5/2}$.

Along our relativistic stellar-sequence contraction track ($M_b = 1.55\,M_\odot$, $\Gamma_{\mathrm{eff}} = 1.48 \to 2.48$, $R = 46.0 \to 12.2\,\mathrm{km}$, $f_{\mathrm{GR}} = 418.37 \to 1762.28\,\mathrm{Hz}$, $\tau_{\mathrm{GW}} = 6861.8 \to 230.0\,\mathrm{ms}$ — explicitly a 1D equilibrium sequence, **not** a 3D hydrodynamic simulation), the exact multiplicative identity

$$\frac{f_{\mathrm{CA,mono}}}{f_{\mathrm{GR}}} = \frac{f_{\mathrm{Cow}}}{f_{\mathrm{GR}}} \cdot \frac{f_{\mathrm{CA,mono}}^{\mathrm{red}}}{f_{\mathrm{Cow}}} \cdot \frac{1}{\langle e^{\nu/2}\rangle_{M_b}}$$

holds to relative error `< 1e-13` at every epoch, revealing:
- **Relativistic Cowling** (`f_Cow`): $+11.37\%$ ($t = 0.05\,\mathrm{s}$) to $+23.46\%$ ($t = 1.20\,\mathrm{s}$).
- **Monopole `Case A`, unredshifted** (`f_CA_mono`): $+14.42\%$ to $+63.13\%$.
- **Monopole `Case A`, lapse-redshifted** (`f_CA_mono_red`): $+17.50\%$ to $+21.34\%$ for $t_{\mathrm{pb}} \in [0.35, 3.50]\,\mathrm{s}$.
- **Multipole `Case A`, unredshifted** (`f_CA_mult`): $+1.88\%$ to $+31.78\%$.
- **Multipole `Case A`, lapse-redshifted** (`f_CA_mult_red`): $-8.78\%$ to $-2.29\%$ ($-3.69\%$ to $-2.29\%$ for $t_{\mathrm{pb}} \ge 0.35\,\mathrm{s}$).
- **Pure Newtonian** (`f_N_full`): $-54.19\%$ to $-19.29\%$.

An independent pure-Python RK4 TOV + Cowling solver matches the C++17 solver at $\Gamma = 2, K = 100, \rho_{b,c} = 3\times 10^{-3}, N = 400$ to relative error `4.61e-8` ($M$), `1.11e-5` ($R$), and `4.72e-7` ($f_{\mathrm{Cow}}$). Over $8\times$ grid refinement ($N = 200 \to 1600$), $f_{\mathrm{GR}}$ drifts by `0.021%` (`2304.88 -> 2304.39 Hz`) and $\tau_{\mathrm{GW}}$ by `0.08%` (`136.88 -> 136.99 ms`). For $\ell = 3$ vs $\ell = 2$ at the same model, Cowling bias halves (`+6.01%` vs `+12.14%`) while $\tau_{\mathrm{GW}}$ grows from `136.9 ms` to `13.54 s`.

---

## Theorem 3 — GR Brunt–Väisälä Scaling & Avoided Crossing (`src/prove_theorem_3.py`)

In isotropic Schwarzschild coordinates, $r = r_{\mathrm{iso}}(1+u)^2$ with $u = M/(2r_{\mathrm{iso}})$, $\alpha = (1-u)/(1+u)$, $\phi = 1+u$, and $\mathcal{C} = 2u/(1+u)^2$, satisfying $\alpha^2 = 1 - 2\mathcal{C}$ identically. The kinematic factor in Müller, Janka & Marek (2013) Eq. (14) expands as:

$$\sqrt{\alpha\,\phi^{-4}} = 1 - \frac{3}{2}\mathcal{C} + \mathcal{O}(\mathcal{C}^2),$$

matching Eq. (16)'s $(1 - \mathcal{C})^{3/2}$ through $\mathcal{O}(\mathcal{C}^1)$ and giving inverse overestimation $+22.28\%$ at $\mathcal{C} = 0.12$ — closely aligned with the MJM (2013) p. 10 models `M15` ($1100\,\mathrm{Hz}$, $+19.57\%$ vs `G15` $920\,\mathrm{Hz}$) and `N15` ($510\,\mathrm{Hz}$, $-44.57\%$). For the $2\times 2$ $g_1 \leftrightarrow f$ avoided crossing (`arXiv:2008.00419`), eigenvalues are $\frac{f_f+f_g}{2} \pm \frac{1}{2}\sqrt{(f_f-f_g)^2 + 4V^2}$, minimum gap $2|V|$, epoch shift $\Delta t_{\mathrm{ac}} = -\Delta f_{\mathrm{bias}}/(\dot f_f - \dot f_g)$ ($53.6\,\mathrm{ms}$ for a $150\,\mathrm{Hz}$ bias at $2.8\,\mathrm{kHz/s}$ relative slope), and Landau–Zener diabatic probability $P_{\mathrm{LZ}} = \exp(-4\pi^2 V^2 / |\dot f_f - \dot f_g|)$.

---

## Theorem 4 — Arbitrary-$\ell$ Zerilli Equivalence, Universal Relations & Sign-Flip Audit (`src/prove_theorem_4.py`)

SymPy verifies for **arbitrary symbolic $\ell$**, $r$, $M$, and $\omega$ that the vacuum Detweiler–Lindblom (1985) polar equations transform identically (`residual = 0`) via

$$K_{\mathrm{DL}} = \frac{n(n+1)r^2 + 3nMr + 6M^2}{r^2(nr + 3M)}Z + \frac{dZ}{dr_*}, \qquad H_1^{\mathrm{DL}} = \frac{nr^2 - 3nMr - 3M^2}{(r-2M)(nr+3M)}Z + \frac{r^2}{r-2M}\frac{dZ}{dr_*}$$

($n = (\ell-1)(\ell+2)/2$) into the Zerilli equation $d^2 Z/dr_*^2 + (\omega^2 - V_Z(r))Z = 0$, with exact algebraic constraint

$$(3M + nr) H_0 = \left(nr - \frac{\omega^2 r^3}{1-2M/r} - \frac{M(3M-r)}{r-2M}\right) K_{\mathrm{DL}} - \left(\frac{(n+1)M}{r} - \omega^2 r^2\right) H_1^{\mathrm{DL}}.$$

Comparing the printed universal relations of `arXiv:2110.03131v1` Eqs. (3)–(5) and `arXiv:2509.19724v1` Eqs. (1) & (3) against Table 1 of `arXiv:2607.22909v1` (both visually verified on rendered PNG pages) surfaces two typesetting sign flips in `arXiv:2607.22909v1` Table 1:
1. Row 3 (`Sotani et al. 2019`): printed $c_4 = -13.7809$ vs $+13.7809$ in `arXiv:2110.03131` Eq. (4). At $x = 0.30$, this flips $f$ from `+1.398451 kHz` to `-1.082111 kHz` ($\Delta = 2.480562\,\mathrm{kHz}$).
2. Row 5 (`Sotani et al. 2021` surface gravity): printed $c_4 = +0.0600$ vs $-0.0600$ in `arXiv:2110.03131` Eq. (5). At $\bar{x}_3 = 3.50$, this shifts $f$ by `+1.470000 kHz`.

Note: `arXiv:2607.22909v1`'s prose places the Sotani & Sumiyoshi (2019) curve close to the simulation track around 300–370 ms, indicating their plotting code likely used the original positive sign; both discrepancies are therefore documented strictly as Table 1 typesetting sign flips.

Finally, for any fractional frequency bias $\epsilon_f = (f_{\mathrm{approx}} - f_{\mathrm{GR}})/f_{\mathrm{GR}}$, inferred mean density scales as $\delta\bar{\rho}/\bar{\rho} = 2\epsilon_f + \epsilon_f^2$, radius at fixed mass as $(1+\epsilon_f)^{-2/3}-1$, and compactness at fixed mass as $(1+\epsilon_f)^{2/3}-1$ (e.g., $\epsilon_f = +20\%$ implies $+44.0\%$ error in $\bar{\rho}$ and $-11.4\%$ in $R$).

---

## Theorem 5 — Phase Dephasing, Cramér–Rao Bias Dominance & Legacy Archive Audit (`src/prove_theorem_5.py`)

Integrating $\Delta\Phi = 2\pi\int [f_{\mathrm{approx}}(t) - f_{\mathrm{GR}}(t)]\,dt$ along the $M_b = 1.55\,M_\odot$ contraction track across the main post-bounce window $[0.20, 1.20]\,\mathrm{s}$ yields:
- `f_CA_mono`: `+452.04` GW cycles (`+2840.3 rad`).
- `f_CA_mono_red`: `+195.39` GW cycles (`+1227.6 rad`).
- `f_CA_mult`: `+177.40` GW cycles (`+1114.6 rad`).
- `f_Cow`: `+221.01` GW cycles (`+1388.6 rad`).
- `f_CA_mult_red`: `-29.75` GW cycles (`-186.9 rad`, `6.6x` smaller than `f_CA_mono_red`).
- `f_N_full`: `-228.54` GW cycles (`-1436.0 rad`).

The 1-radian decoherence time at $f_0 = 1\,\mathrm{kHz}$ is $t_{\mathrm{dec}} = 1/(2\pi f_0 |\epsilon_f|)$ (`0.796 ms` at $20\%$ bias). For a narrowband signal of duration $T = 0.2\,\mathrm{s}$ and $\mathrm{SNR} = 10$, the Cramér–Rao frequency uncertainty is $\sigma_f = \sqrt{3}/(\pi\,\mathrm{SNR}\,T) = 0.2757\,\mathrm{Hz}$, so a $20\%$ systematic bias at $1\,\mathrm{kHz}$ exceeds statistical uncertainty by **`725.5 sigma`**.

Read-only inspection of the prior exploratory 32,768-row barotropic TOV archive (`data/legacy_archive_summary.json`) records five limitations explaining why it is **not** used as primary GR QNM evidence: (1) `DeltaE = 0` hardcoded across all rows; (2) unphysically stiff EOS (median $M_{\max} = 3.42\text{–}3.49\,M_\odot$); (3) `R_Newton_same_Pc` evaluated at fixed $P_c$ rather than fixed $M_b$; (4) Newtonian Kepler proxy `f_dyn_Hz` omitting GR QNMs, metric perturbations, and lapse redshift; and (5) 2nd-order midpoint integrator with $R_{1.4} = 15.25\text{–}19.09\,\mathrm{km}$ (grid-halving ratio `2.3x`).

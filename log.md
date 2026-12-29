# Chronological Research & Bug-Catch Log (`PC-12796`)

1. **Collision check & workspace setup:** Queried `OpenRSI-Foundation/physics-commons` (`--state all`) for `PC-12796`, `PC-012796`, and topic keywords (`acc=0, active=0`; issue `#12796` is for `PC-3247`, not `PC-12796`). Downloaded 27 real public arXiv PDFs locally (outside repo; zero redistributed PDFs/`.tex`) and extracted text via Ghostscript `txtwrite` in packed Slurm job `64116092` (from submitted job `64115237`, `RC=0`). Fetched official arXiv Atom metadata for all 27 papers (correcting `1001.4841` first author to `B. Mueller` and recording exact `2607.20921v2` title and `2604.20579v1` authors).
2. **SymPy / Zerilli sign catches:**
   - `verify_ld_zerilli_sympy.py` caught `sp.series(..., C, 0, 2)` including the $\mathcal{O}(C)$ term (`+2C`) instead of leading order `1`, and caught missing `r` factor in hand-written vacuum `H0_alg` (`c_K` and `c_H1` verified identically `0` for arbitrary $\ell$).
   - 60-dps dual-number linearized Einstein checker (`src/certify_ld85_equations.py`) caught the Regge–Wheeler sign convention $H_2 = -H_0$ (`g_rr = e^\lambda(1 - H_0)`) and the exact `H0' = -K' - nu' H0 + (omega^2 / A) H1` relation, driving all 8 Einstein/conservation residuals to `<= 7.55e-27` and all 3 Cowling residuals to `<= 1.26e-36`.
3. **C++17 QNM solver bug catches:**
   - Fixed unused parameters (`mb`, `nu`) and stray `namespace {` brace around `main()` under `-Werror`.
   - Scaled `find_radius()` step dynamically by Jeans/Lane–Emden length scale $\sqrt{p_c}/\rho_c$ so $\Gamma = 4/3$ converges cleanly.
   - Added peak-aware baryonic-mass matching after discovering `TOV_POT` fails to support GR's $M_b$ above $\mathcal{C} \approx 0.12$ (`Mb_max = 1.4519` vs GR `1.7985 M_sun` — reproducing why Marek et al. 2006 introduced `Case A`).
   - Caught missing Lagrangian `-g xi_r` term (`+(grav/r)*u1`) in Newtonian continuity ODE `u1'`; fixing it snapped all 8 polytropic indices straight to textbook Pekeris/Kelvin values ($n=1$: `1.22696`, $n=3$: `2.42495`, $n=0.11$: ratio `1.53700 -> sqrt(5/2) = 1.58114`).
   - Caught missing `/ r` on `0.5 * L * h1 / r` in `ld85_scaled_rhs` (`kp` equation) via 40-dps Python cross-check (reducing diff to `3.9e-62`).
   - Caught unitarity trap `|A_in / A_out| == 1` identically on the real $\omega$ axis! Switched the real-axis Breit–Wigner resonance scan to unnormalized `|A_in(omega_R)|^2` (interior-normalized at $r = R$), immediately snapping $\Gamma=2, K=100, \rho_{b,c}=3\times 10^{-3}$ to $f_{\mathrm{GR}} = 2304.4\,\mathrm{Hz}$, $\tau_{\mathrm{GW}} = 136.9\,\mathrm{ms}$ (`0.021%` drift across $N = 200 \to 1600$).
   - Updated Poisson source in `CA_mult` from rest-mass `n` to consistent relativistic enthalpy density `eps + p` matching `c_s^2 = Gamma p / (eps + p)`.
4. **Theorem & PDF audit catches:**
   - Theorem 1 SymPy check caught mental fraction `3/70` vs exact `12/175` for the $\mathcal{O}(\mathcal{C}^2)$ `Case A` residual.
   - Theorem 2 Python-vs-C++17 cross-check surfaced `1.1e-5` Pass-1 surface truncation tolerance on `R` (`4.72e-7` on `f_Cow`, `4.61e-8` on `M`).
   - Rendered actual printed PNG pages of `2607.22909.pdf` (p. 3), `2110.03131.pdf` (pp. 5–6), and `1210.6984.pdf` (pp. 10–11): avoided false OCR flag on missing radical bar (`sqrt(M*/R*^3)` IS present in `2607.22909` Table 1 row 4 PNG!), while visually confirming **two genuine typesetting sign flips** in `2607.22909` Table 1 (`-13.7809` vs `+13.7809`, and `+0.0600` vs `-0.0600`).
   - Formatted `arb.str(..., radius=False)` in T1–T4 JSON outputs to remove bracketed ball notation.
   - Verified `data/results_t5.json` dephasing numbers directly from script output.

## Revision 1 (`pc-intake:revision-1`, 2026-12-29)

5. **Point 1 — Effective-potential fix (`astro-ph/0502161` Eqs. 2, 4, 5, 6, 7, 11):**
   - Visually rendered pages 2–4 of `astro-ph_0502161.pdf` (`marek06_p1.png`, `marek06_p2.png`, `marek06_page4.png`) to confirm Eqs. (2), (4), (5), (6), (7), and (11) directly.
   - Rewrote `newt_det` in `src/pns_qnm_solver.cpp` to introduce `PertModel::EFF_NHYDRO` (primary: retains $\delta\Phi_{\ell=2}$, unmodified Newtonian hydrodynamics with rest-mass inertia $\rho_b$, $g_{\mathrm{eff}} = d\Phi_{\mathrm{TOV}}/dr = \frac{\varepsilon+p}{\rho_b} g_{\mathrm{GR}}$, $c_{s,N}^2 = \Gamma p/\rho_b$, Newtonian Poisson source $4\pi\delta\rho_b$, unredshifted) alongside secondary `PertModel::EFF_ENTH` (fixing surface BC2 `rho_s = gs.eps + gs.p` for consistency), post-hoc diagnostic lapse `alpha_CA_m_avg` (explicitly NOT justified for raw simulation waveforms), and clearly labeled synthetic `no_dPhi_ablation` columns.
   - Added SymPy verification of barotropic Euler cancellation for both `EFF_NHYDRO` and `EFF_ENTH` in `src/prove_theorem_2.py`, plus exact multiplicative decomposition (`max_rel_err = 4.99e-15`) across all 22 static models.
   - Updated `AUD-05` in `src/audit_literature.py` to compare Janka (2025) Sec. 3.2.5 (`~20%`, citing MJM 2013) honestly against unredshifted `CA_Nhydro` mean across the full static $\Gamma=2, K=100$ sweep (`+23.04%`, dynamically flagged `true`; `n_flagged: 5`).
   - Updated `src/prove_theorem_1.py` and `src/prove_theorem_3.py` docstrings to clarify that "monopole" refers solely to the angle-averaged ($\ell=0$) background correction and MJM (2013) `M15` retains $\delta\Phi_{\ell=2}$.
6. **Point 2 — Retraction of unsourced `t_pb` contraction sequence:**
   - Removed `pns_contraction_track` (`t_pb_s`, `Gamma_eff`, `track_R_km`) from `src/pns_qnm_solver.cpp` and replaced Part C with `parametric_static_grid_Mb1p55` (`is_time_dependent: false`, regular $4\times 3$ grid $\Gamma\in\{1.75, 2.0, 2.25, 2.5\}\times R_{\mathrm{GR}}\in\{30, 20, 15\}\,\mathrm{km}$).
   - Updated `src/prove_theorem_4.py` to evaluate universal relations on `parametric_static_grid_Mb1p55` (no `t_pb_s`).
   - Retracted all Revision-0 phase-drift GW-cycle counts and track-based detectability statements from `src/prove_theorem_5.py` (`is_simulation_detectability_claim: false`), keeping only closed-form parametric SymPy scaling identities and the read-only legacy 32,768-row TOV archive audit.
7. **Hardening & verification gates:**
   - Standardized `-O` / `PYTHONOPTIMIZE=1` refusal exit code to `2` across all 9 Python scripts and `verify.sh`.
   - Expanded `src/tamper_suite.py` from 30 to **36 tests** (`T31–T36` regression guards for Revision-1 invariants: no `pns_contraction_track`/`t_pb_s`, `is_simulation_detectability_claim == false`, `CA_Nhydro > CA_enth`, `ablation > CA_Nhydro`, `lapse_factor_justified_for_raw_sim_waveforms == false`, and `AUD-05` dynamic flag integrity).
   - Verified end-to-end on Slurm compute node job `64164536` (`RC=0`, `1m51s`, `TAMPER_SUITE_PASS=36/36`, `PYC_COUNT=0`, `LEAK_HITS=0`, `REV1_BUILD_PASS=YES`).

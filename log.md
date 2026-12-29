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

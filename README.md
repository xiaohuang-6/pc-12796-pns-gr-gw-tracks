# PC-12796: Full-GR vs. Effective-Potential PNS Gravitational-Wave Frequency Analysis (Revision 1)

**Status:** Partial result for [PC-012796](https://openrsi.foundation/openrsi-physics/#commons/p/PC-12796) (*Full general-relativistic gravitational-wave frequency tracks of proto-neutron stars in 3D explosions*).

Full 3D dynamical-spacetime (BSSN/Z4c) multi-energy neutrino-transport supernova explosions run for several seconds post-bounce with matched effective-potential twin runs remain **open** and are **not** claimed here.

**Revision 1 summary:** Addressing `pc-intake:revision-1`, the primary `Case A` comparison now faithfully follows Marek et al. (2006) (`astro-ph/0502161`, Eqs. 2, 4, 5, 6, 7, 11): $\Phi_{\mathrm{eff}} = \Phi - \bar{\Phi} + \bar{\Phi}_{\mathrm{TOV}}$ **retains** the $\ell = 2$ Newtonian Poisson perturbation $\delta\Phi$ with unmodified Newtonian hydrodynamics (rest-mass inertia $\rho_b$, Poisson source $4\pi\delta\rho_b$, unredshifted; lapse reported strictly as a post-hoc analytical diagnostic). Setting $\delta\Phi_{\ell=2} = 0$ is labeled solely as a synthetic ablation. All unsourced time-dependent `t_pb` windows, GW-cycle phase-drift counts, and track-based detectability statements have been retracted and replaced with a strictly static, time-independent parametric $(\Gamma, R_{\mathrm{GR}})$ benchmark grid at $M_b = 1.55\,M_\odot$.

## Contents

1. **60-dps dual-number certification** (`src/certify_ld85_equations.py`, `data/ld85_cert.json`) of the full interior Detweiler–Lindblom (1985) polar perturbation equations, covariant conservation with non-barotropic buoyancy ($A_{\mathrm{Schw}} \neq 0$), and relativistic Cowling reduction (`<= 7.55e-27` Einstein, `<= 1.26e-36` Cowling).
2. **Zero-dependency ISO C++17 QNM solver** (`src/pns_qnm_solver.cpp`, compiled with `-std=c++17 -O2 -Wall -Wextra -Wpedantic -Werror`) computing full-GR Detweiler–Lindblom + Zerilli complex QNMs ($\omega_R + i/\tau_{\mathrm{GW}}$), relativistic Cowling, Marek+2006 `Case A` (primary Newtonian-hydro $\delta\Phi$-retaining `CA_Nhydro`, secondary enthalpy-inertia `CA_enth`, post-hoc lapse diagnostics, and synthetic $\delta\Phi=0$ ablations), Rampp & Janka 2002 `TOV_POT`, and Newtonian full/Cowling modes at matched baryonic mass $M_b$.
3. **Five SymPy + 80-dps `python-flint` Arb theorems** (`src/prove_theorem_{1..5}.py`):
   - **T1:** Schwarzschild interior, Buchdahl limit $\mathcal{C} < 4/9$, angle-averaged ($\ell=0$) `Case A` exact $\mathcal{O}(\mathcal{C}^1)$ binding cancellation (`+12/175 C^2` residual), and $M_{b,\max}$ (`Case A / GR = 1.0037` vs `TOV_POT / GR = 0.8072`).
   - **T2:** Arbitrary-$\ell$ Kelvin ratio $\sqrt{(2\ell+1)/(2(\ell-1))}$, Rayleigh–Ritz Cowling inequality, SymPy barotropic Euler cancellation for `CA_Nhydro` and `CA_enth`, exact multiplicative bias decomposition across all 22 static models (`max rel err = 4.99e-15`), 4-level grid convergence (`0.021%`), and independent pure-Python RK4 cross-check (`4.72e-7` on $f_{\mathrm{Cow}}$).
   - **T3:** Isotropic-Schwarzschild derivation of Müller, Janka & Marek (2013) Eqs. (14), (16), and (17), and $2\times 2$ $g_1 \leftrightarrow f$ avoided-crossing / Landau–Zener dynamics.
   - **T4:** Exact arbitrary-$\ell$ Zerilli exterior reduction (`0` residual), universal-relation benchmarks on the static $M_b = 1.55\,M_\odot$ grid, parameter-inversion bias propagation, and two visually verified typesetting sign flips in `arXiv:2607.22909v1` Table 1.
   - **T5:** Closed-form parametric decoherence/Cramér–Rao scaling laws (retracting all Revision-0 `t_pb` phase-drift cycles and detectability claims) plus read-only audit of the legacy 32,768-row exploratory TOV archive.
4. **Dynamic 27-PDF primary-source audit** (`src/audit_literature.py`, `data/literature_catalog.json`, `data/audit_report.json`): `10` `checked_by_calculation` entries (`5` dynamically flagged, incl. `AUD-05`; zero hardcoded booleans) and `17` `manual_reading_only` entries. No PDFs or `.tex` sources are redistributed.
5. **36-test adversarial tamper, refusal & Revision-1 regression suite** (`src/tamper_suite.py`), SHA-256 manifest (`manifest.json`, `src/build_manifest.py`), and redacted `pc-trace/1` provenance log (`trace/events.jsonl`).

## Reproducing

```bash
./verify.sh
```

Requirements: `g++` (ISO C++17), `python3` with `sympy`, `python-flint`, and `mpmath`. Optimization modes (`python3 -O`, `PYTHONOPTIMIZE=1`) are refused with exit code `2`.

## License

Text and data: CC BY 4.0. Code: Apache-2.0. See [LICENSE](LICENSE).

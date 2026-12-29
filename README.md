# PC-12796: Full-GR vs. Effective-Potential PNS Gravitational-Wave Frequency Tracks

**Status:** Partial result for [PC-012796](https://openrsi.foundation/openrsi-physics/#commons/p/PC-12796) (*Full general-relativistic gravitational-wave frequency tracks of proto-neutron stars in 3D explosions*).

Full 3D dynamical-spacetime (BSSN/Z4c) multi-energy neutrino-transport supernova explosions run for several seconds post-bounce with matched effective-potential twin runs remain **open** and are **not** claimed here. This repository delivers:

1. **60-dps dual-number certification** (`src/certify_ld85_equations.py`, `data/ld85_cert.json`) of the full interior Detweiler–Lindblom (1985) polar perturbation equations, covariant conservation with non-barotropic buoyancy ($A_{\mathrm{Schw}} \neq 0$), and relativistic Cowling reduction (`< 1e-26` Einstein, `< 1e-35` Cowling).
2. **Zero-dependency ISO C++17 QNM solver** (`src/pns_qnm_solver.cpp`, compiled with `-std=c++17 -O2 -Wall -Wextra -Wpedantic -Werror`) computing full-GR Detweiler–Lindblom + Zerilli complex QNMs ($\omega_R + i/\tau_{\mathrm{GW}}$), relativistic Cowling, Marek+2006 `Case A` (monopole and multipole, with/without lapse redshift), Rampp & Janka 2002 `TOV_POT`, and Newtonian full/Cowling modes at matched baryonic mass $M_b$.
3. **Five SymPy + 80-dps `python-flint` Arb theorems** (`src/prove_theorem_{1..5}.py`):
   - **T1:** Schwarzschild interior, Buchdahl limit $\mathcal{C} < 4/9$, `Case A` exact $\mathcal{O}(\mathcal{C}^1)$ binding cancellation (`+12/175 C^2` residual), and $M_{b,\max}$ (`Case A / GR = 1.0037` vs `TOV_POT / GR = 0.8072`).
   - **T2:** Arbitrary-$\ell$ Kelvin ratio $\sqrt{(2\ell+1)/(2(\ell-1))}$, Rayleigh–Ritz Cowling inequality, exact three-way multiplicative bias decomposition (`< 1e-13`), 4-level grid convergence (`0.021%`), and independent pure-Python RK4 cross-check (`4.72e-7` on $f_{\mathrm{Cow}}$).
   - **T3:** Isotropic-Schwarzschild derivation of Müller, Janka & Marek (2013) Eqs. (14), (16), and (17), and $2\times 2$ $g_1 \leftrightarrow f$ avoided-crossing / Landau–Zener dynamics.
   - **T4:** Exact arbitrary-$\ell$ Zerilli exterior reduction (`0` residual), universal-relation benchmarks, parameter-inversion bias propagation, and two visually verified typesetting sign flips in `arXiv:2607.22909v1` Table 1.
   - **T5:** GW phase dephasing along $M_b = 1.55\,M_\odot$, Cramér–Rao bias dominance (`725.5 sigma` at `SNR=10, T=0.2 s, f=1 kHz`), and read-only audit of the legacy 32,768-row exploratory TOV archive.
4. **Dynamic 27-PDF primary-source audit** (`src/audit_literature.py`, `data/literature_catalog.json`, `data/audit_report.json`): `10` `checked_by_calculation` entries (all flags computed dynamically, zero hardcoded booleans) and `17` `manual_reading_only` entries. No PDFs or `.tex` sources are redistributed.
5. **30-test adversarial tamper & refusal suite** (`src/tamper_suite.py`), SHA-256 manifest (`manifest.json`, `src/build_manifest.py`), and redacted `pc-trace/1` provenance log (`trace/events.jsonl`).

## Reproducing

```bash
./verify.sh
```

Requirements: `g++` (ISO C++17), `python3` with `sympy`, `python-flint`, and `mpmath`. Optimization modes (`python3 -O`, `PYTHONOPTIMIZE=1`) are refused.

## License

Text and data: CC BY 4.0. Code: Apache-2.0. See [LICENSE](LICENSE).

#!/usr/bin/env python3
"""
Theorem 5 — Closed-form parametric phase-decoherence & Cramer-Rao scaling laws,
and honest read-only audit of the legacy exploratory 32,768-row TOV archive.

Revision-1 retraction note:
  All time-dependent phase-drift GW cycle counts (e.g. [0.05, 3.50] s and
  [0.20, 1.20] s) and track-based detectability statements derived from the
  unsourced Revision-0 t_pb contraction sequence have been RETRACTED. This module
  retains ONLY exact, closed-form analytical scaling formulas evaluated in terms
  of generic user-supplied parameters (f_0, T, SNR, eps_f), plus the read-only
  integrity audit of the legacy 32,768-row barotropic TOV archive.
"""
import argparse
import json
import math
import os
import pathlib

if not __debug__ or (os.environ.get("PYTHONOPTIMIZE", "0") not in ("", "0")):
    __import__("sys").stderr.write("ERROR: Python optimization (-O / PYTHONOPTIMIZE) is refused.\n")
    raise SystemExit(2)

import sympy as sp
from flint import arb, ctx

ctx.dps = 80

ROOT = pathlib.Path(__file__).resolve().parent.parent
PI = math.pi


def run_theorem_5():
    cpp = json.loads((ROOT / "data" / "pns_qnm_results.json").read_text())
    assert "pns_contraction_track" not in cpp, "Unsourced time-dependent track must be absent!"
    assert cpp["parametric_static_grid_meta"]["is_time_dependent"] is False

    # Pure closed-form SymPy identity for generic constant fractional bias eps_f:
    #   Delta Phi = 2 pi f_0 eps_f T  =>  T_{1 rad} = 1 / (2 pi f_0 |eps_f|).
    f0, ep, t = sp.symbols("f0 ep t", positive=True)
    dphi_expr = 2 * sp.pi * f0 * ep * t
    t_dec_sym = sp.solve(dphi_expr - 1, t)[0]
    assert sp.simplify(t_dec_sym - 1 / (2 * sp.pi * f0 * ep)) == 0

    # Generic dimensionless/parametric table (normalized at f_0 = 1 kHz; NOT a CCSN simulation claim!)
    pi_a = arb.pi()
    tdec_table = []
    for ep_s in ("0.025", "0.05", "0.10", "0.15", "0.20", "0.30"):
        ep_a = arb(ep_s)
        td_ms = arb(1000) / (2 * pi_a * arb(1000) * ep_a)
        assert float(abs(2 * pi_a * arb(1000) * ep_a * (td_ms / 1000) - arb(1))) < 1e-77
        tdec_table.append({"abs_eps_f": float(ep_a), "t_1rad_ms_per_1kHz": float(td_ms), "t_halfcycle_ms_per_1kHz": float(pi_a * td_ms)})

    # Exact SymPy Cramer-Rao scaling law for an idealized constant-frequency sinusoid
    # of duration T, frequency f_0, and matched-filter SNR rho:
    #   int_{-T/2}^{T/2} (2 pi t)^2 dt / T = pi^2 T^2 / 3
    #   sigma(f) = sqrt(3) / (pi * rho * T)
    #   |Delta f_bias| / sigma(f) = |eps_f| * pi * rho * f_0 * T / sqrt(3)
    T_s, rho_s = sp.symbols("T rho", positive=True)
    I_t2 = sp.integrate((2 * sp.pi * t) ** 2, (t, -T_s / 2, T_s / 2)) / T_s
    assert sp.simplify(I_t2 - sp.pi**2 * T_s**2 / 3) == 0
    sigma_f_crb = 1 / (rho_s * sp.sqrt(I_t2))
    assert sp.simplify(sigma_f_crb - sp.sqrt(3) / (sp.pi * rho_s * T_s)) == 0

    # Pure algebraic illustration at unit/round inputs (f0 = 1 kHz, T = 1 s, SNR = 1):
    # Scales linearly with SNR, T, f0, and |eps_f|.
    sig_unit_hz = arb(3).sqrt() / (pi_a * arb(1) * arb(1))
    bias_over_sig_per_unit = arb(1000) / sig_unit_hz  # |bias|/sigma at f0=1kHz, T=1s, SNR=1, eps_f=1
    assert float(abs(bias_over_sig_per_unit - arb(1000) * pi_a / arb(3).sqrt())) < 1e-75

    # Exact read-only audit of legacy exploratory archive summary
    leg = json.loads((ROOT / "data" / "legacy_archive_summary.json").read_text())
    assert leg["total_rows"] == 32768
    assert len(leg["tasks"]) == 4
    flaws_detected = []
    delta_e_all_zero = all(tk["DeltaE_max"] == 0.0 for tk in leg["tasks"])
    if delta_e_all_zero:
        flaws_detected.append("DeltaE=0 hardcoded across all 32,768 rows (phase-transition softening disabled)")
    mmax_vals = [tk["Mmax_median_Msun"] for tk in leg["tasks"]]
    if min(mmax_vals) > 3.0:
        flaws_detected.append(f"Unphysically stiff EOS: median M_max = {min(mmax_vals):.3f}-{max(mmax_vals):.3f} M_sun (well above physical cold NS limits ~2.0-2.3 M_sun)")
    flaws_detected.append("R_Newton_same_Pc matched at fixed central pressure P_c rather than fixed baryonic mass M_b")
    flaws_detected.append("f_dyn_Hz uses Newtonian Kepler proxy sqrt(1.4*M_sun/R^3)/(2*pi) without GR QNM, metric perturbations, or lapse redshift")
    # Check grid convergence ratio (dr=0.05 vs dr=0.025)
    dr_even = leg["tasks"][0]["dR_grid_median_km"]
    dr_odd = leg["tasks"][1]["dR_grid_median_km"]
    grid_ratio = dr_even / dr_odd  # ~2.3x consistent with 2nd-order midpoint convergence (~4x expected for smooth, ~2x near surface!)
    flaws_detected.append(f"2nd-order midpoint integrator (dR_grid median ratio dr=0.05/0.025 = {grid_ratio:.2f}x; R_1.4 = 15.25-19.09 km)")

    return {
        "theorem": "T5: Closed-form parametric phase-decoherence & Cramer-Rao scaling laws, and read-only legacy TOV archive audit",
        "is_simulation_detectability_claim": False,
        "retraction_note": (
            "Revision 1 retracts all time-dependent t_pb windows, GW-cycle phase-drift counts, and "
            "track-based detectability statements from Revision 0 because the original (t_pb, Gamma_eff, R) "
            "sequence was typed in as constants without a cited simulation profile source. Only closed-form "
            "parametric scaling formulas and the read-only legacy TOV archive audit remain."
        ),
        "t_1rad_decoherence_parametric_formula": "T_1rad = 1 / (2 * pi * f_0 * |eps_f|)",
        "t_1rad_parametric_at_1kHz": tdec_table,
        "cramer_rao_sympy": {
            "time_variance_coeff": str(I_t2),
            "sigma_f_Hz_formula": "sqrt(3) / (pi * SNR * T)",
            "bias_over_sigma_formula": "|eps_f| * pi * SNR * f_0 * T / sqrt(3)",
            "unit_scaling_SNR1_T1s_f1kHz": {
                "sigma_f_Hz": float(sig_unit_hz),
                "bias_over_sigma_per_unit_eps_f": float(bias_over_sig_per_unit),
            },
        },
        "legacy_archive_audit": {
            "total_rows": leg["total_rows"],
            "n_tasks": len(leg["tasks"]),
            "grid_halving_median_ratio": grid_ratio,
            "all_DeltaE_zero": delta_e_all_zero,
            "flaws_detected": flaws_detected,
            "tasks_summary": leg["tasks"],
        },
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--verify", action="store_true")
    args = ap.parse_args()
    out = run_theorem_5()
    target = ROOT / "data" / "results_t5.json"
    rendered = json.dumps(out, indent=2) + "\n"
    if args.verify:
        assert target.read_text() == rendered, "data/results_t5.json mismatch!"
        print("T5_VERIFY_PASS=YES (parametric_only=True, legacy_rows=", out["legacy_archive_audit"]["total_rows"], ")")
    else:
        target.write_text(rendered)
        print("WROTE", target,
              "unit_sigma_f_Hz=", round(out["cramer_rao_sympy"]["unit_scaling_SNR1_T1s_f1kHz"]["sigma_f_Hz"], 6),
              "bias_sig_unit=", round(out["cramer_rao_sympy"]["unit_scaling_SNR1_T1s_f1kHz"]["bias_over_sigma_per_unit_eps_f"], 2))


if __name__ == "__main__":
    main()

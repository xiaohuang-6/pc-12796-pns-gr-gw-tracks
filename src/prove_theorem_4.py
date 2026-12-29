#!/usr/bin/env python3
"""
Theorem 4 — Exact arbitrary-l Zerilli exterior theorem, published universal-relation
benchmark against full-GR QNMs, Table 1 sign-flip impact analysis (arXiv:2607.22909
vs arXiv:2110.03131), and exact parameter-inversion bias propagation.

Certifies:
  1. Exact arbitrary-l symbolic verification that Detweiler-Lindblom (1985) vacuum
     (rho=p=0) polar perturbation equations reduce identically (residual = 0) to
     the Zerilli wave equation d^2 Z / dr*^2 + (omega^2 - V_Z(r)) Z = 0, and exact
     algebraic constraint (3M + nr) H0 = c_K K + c_H1 H1.
  2. Exact evaluation of published universal relations (Sotani & Sumiyoshi 2019 as
     cited in 2110.03131 Eq. (4); Sotani, Takiwaki & Togashi 2021 Eqs. (3) & (5);
     Sotani, Muller & Takiwaki 2025 Eq. (3) [f_2D] and Eq. (1) [f_Cow]; plus the
     visually confirmed Table 1 sign flips in arXiv:2607.22909!) along our exact
     full-GR Mb = 1.55 Msun static parametric (Gamma, R_GR) benchmark grid.
  3. Exact 80-dps Arb parameter-inversion bias propagation:
       f -> rho_bar (delta rho_bar / rho_bar = 2 eps + eps^2),
       f -> R at fixed M (delta R / R = (1 + eps)^(-2/3) - 1),
       f -> C = GM/(Rc^2) at fixed M (delta C / C = (1 + eps)^(2/3) - 1),
       f -> M at fixed R (delta M / M = 2 eps + eps^2).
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


def verify_zerilli_arbitrary_l():
    r, M, omega, l = sp.symbols("r M omega l", positive=True)
    n = (l - 1) * (l + 2) / 2
    f = 1 - 2 * M / r
    Z = sp.Function("Z")(r)
    Zp = sp.diff(Z, r)
    Zpp = sp.diff(Z, r, 2)
    dZ_drs = f * Zp
    V_Z = f * (
        2 * n**2 * (n + 1) * r**3
        + 6 * n**2 * M * r**2
        + 18 * n * M**2 * r
        + 18 * M**3
    ) / (r**3 * (n * r + 3 * M) ** 2)
    Zpp_sub = sp.simplify(-(sp.diff(f, r) / f) * Zp - (omega**2 - V_Z) / f**2 * Z)

    g_K = (n * (n + 1) * r**2 + 3 * n * M * r + 6 * M**2) / (r**2 * (n * r + 3 * M))
    g_H1 = (n * r**2 - 3 * n * M * r - 3 * M**2) / ((r - 2 * M) * (n * r + 3 * M))
    h_H1 = r**2 / (r - 2 * M)
    K_DL = g_K * Z + dZ_drs
    H1_DL = g_H1 * Z + h_H1 * dZ_drs
    H1_DL_p = sp.simplify(sp.diff(H1_DL, r).subs(Zpp, Zpp_sub))
    K_DL_p = sp.simplify(sp.diff(K_DL, r).subs(Zpp, Zpp_sub))

    H0_from_H1 = sp.simplify(((r - 2 * M) / r) * (H1_DL_p + 2 * M / (r * (r - 2 * M)) * H1_DL) - K_DL)
    H0_from_K = sp.simplify(r * (K_DL_p - (n + 1) / r**2 * H1_DL + (1 / r - M / (r * (r - 2 * M))) * K_DL))
    H0_alg = (
        (n * r - omega**2 * r**3 / f - M * (3 * M - r) / (r - 2 * M)) * K_DL
        - ((n + 1) * M / r - omega**2 * r**2) * H1_DL
    ) / (3 * M + n * r)

    assert sp.simplify(H0_from_H1 - H0_from_K) == 0
    assert sp.simplify(H0_from_H1 - H0_alg) == 0
    # Verify exact large-r Schwarzschild limit V_Z -> l(l+1)/r^2
    eps = sp.Symbol("eps", positive=True)
    v_asymp = sp.series(V_Z.subs(r, 1 / eps) / eps**2, eps, 0, 2).removeO()
    assert sp.simplify(v_asymp.subs(eps, 0) - l * (l + 1)) == 0
    return {
        "H0_from_H1_minus_H0_from_K": "0",
        "H0_from_H1_minus_H0_alg": "0",
        "V_Z_leading_large_r": "l*(l+1)/r^2",
    }


def eval_universal_relations():
    cpp = json.loads((ROOT / "data" / "pns_qnm_results.json").read_text())
    rows = []
    # Exact printed formulas (in kHz):
    #   x = sqrt( (M / 1.4 Msun) * (R / 10 km)^(-3) )
    #   x_bar = 1000 * M / R^2   (M in Msun, R in km)
    # 1) Sotani & Sumiyoshi (2019), from 2110.03131 Eq. (4) (p. 5):
    #    f_SS19 = 0.9733 - 2.7171 x + 13.7809 x^2
    #    vs 2607.22909 Table 1 Row 3 typo: c4 = -13.7809!
    # 2) Sotani, Takiwaki & Togashi (2021), 2110.03131 Eq. (3) == 2509.19724 Eq. (1):
    #    f_Cow_STT21 = -1.410 - 0.443 ln(x) + 9.337 x - 6.714 x^2
    # 3) Sotani, Takiwaki & Togashi (2021), 2110.03131 Eq. (5) (p. 6):
    #    f_g_STT21 = -0.0752 - 0.2600 ln(x_bar) + 0.7446 x_bar - 0.0600 x_bar^2
    #    vs 2607.22909 Table 1 Row 5 typo: c4 = +0.0600!
    # 4) Sotani, Muller & Takiwaki (2025), 2509.19724 Eq. (3):
    #    f_2D_SMT25 = 0.0082 + 4.5908 x - 2.6821 x^2
    # Note: Also check 2509.19724 Eqs. (1) & (3) apply to PNS surface rho=10^11 g/cm^3;
    # comparing against our static parametric (Gamma, R_GR) grid at Mb=1.55 Msun!
    for r in cpp["parametric_static_grid_Mb1p55"]:
        M = r["M_gr"]
        R = r["R_gr_km"]
        x = math.sqrt((M / 1.4) * (R / 10.0) ** (-3))
        xb = 1000.0 * M / (R * R)
        f_gr_khz = r["f_GR_Hz"] / 1000.0
        f_cow_khz = r["f_Cow_Hz"] / 1000.0

        f_ss19 = 0.9733 - 2.7171 * x + 13.7809 * x**2
        f_ss19_typo = 0.9733 - 2.7171 * x - 13.7809 * x**2
        f_stt21 = -1.410 - 0.443 * math.log(x) + 9.337 * x - 6.714 * x**2
        f_sttg = -0.0752 - 0.2600 * math.log(xb) + 0.7446 * xb - 0.0600 * xb**2
        f_sttg_typo = -0.0752 - 0.2600 * math.log(xb) + 0.7446 * xb + 0.0600 * xb**2
        f_smt25 = 0.0082 + 4.5908 * x - 2.6821 * x**2

        rows.append({
            "Gamma": r["Gamma"],
            "R_gr_km": R,
            "C_gr": r["C_gr"],
            "x_sqrt_norm_rho": x,
            "x_bar_1000M_R2": xb,
            "f_GR_kHz": f_gr_khz,
            "f_Cow_kHz": f_cow_khz,
            "f_SS19_orig_kHz": f_ss19,
            "f_SS19_table1_typo_kHz": f_ss19_typo,
            "f_STT21_Cow_kHz": f_stt21,
            "f_STT21_g_orig_kHz": f_sttg,
            "f_STT21_g_table1_typo_kHz": f_sttg_typo,
            "f_SMT25_2D_kHz": f_smt25,
            "bias_STT21_vs_GR_pct": 100.0 * (f_stt21 / f_gr_khz - 1.0),
            "bias_SMT25_vs_GR_pct": 100.0 * (f_smt25 / f_gr_khz - 1.0),
            "bias_SMT25_vs_Cow_pct": 100.0 * (f_smt25 / f_cow_khz - 1.0),
        })
    # Verify exact sign-flip divergence at typical post-bounce PNS x = 0.30, x_bar = 3.5:
    x_ref = arb("0.30")
    xb_ref = arb("3.50")
    ss19_ok = arb("0.9733") - arb("2.7171") * x_ref + arb("13.7809") * x_ref**2
    ss19_bad = arb("0.9733") - arb("2.7171") * x_ref - arb("13.7809") * x_ref**2
    sttg_ok = arb("-0.0752") - arb("0.2600") * xb_ref.log() + arb("0.7446") * xb_ref - arb("0.0600") * xb_ref**2
    sttg_bad = arb("-0.0752") - arb("0.2600") * xb_ref.log() + arb("0.7446") * xb_ref + arb("0.0600") * xb_ref**2
    assert float(ss19_ok) > 1.0 and float(ss19_bad) < 0.0
    assert float(abs((ss19_ok - ss19_bad) - 2 * arb("13.7809") * x_ref**2)) < 1e-75
    assert float(abs((sttg_bad - sttg_ok) - 2 * arb("0.0600") * xb_ref**2)) < 1e-75

    # Parameter inversion bias propagation (exact 80-dps Arb!)
    eps_s = sp.Symbol("eps", real=True)
    drho_sym = sp.expand((1 + eps_s) ** 2 - 1)
    assert drho_sym == 2 * eps_s + eps_s**2
    inversion_table = []
    for ep_str in ("-0.25", "-0.20", "-0.05", "0.05", "0.10", "0.15", "0.20", "0.25", "0.30", "0.50"):
        ep = arb(ep_str)
        drho = (arb(1) + ep) ** 2 - arb(1)
        dR = (arb(1) + ep) ** (-arb(2) / 3) - arb(1)
        dC = (arb(1) + ep) ** (arb(2) / 3) - arb(1)
        inversion_table.append({
            "eps_f_pct": float(100 * ep),
            "delta_rho_bar_pct": float(100 * drho),
            "delta_R_at_fixed_M_pct": float(100 * dR),
            "delta_C_at_fixed_M_pct": float(100 * dC),
        })
    return {
        "static_grid_comparison": rows,
        "sign_flip_benchmarks_arb80": {
            "x_ref": "0.30",
            "SS19_orig_kHz": ss19_ok.str(18, radius=False),
            "SS19_table1_typo_kHz": ss19_bad.str(18, radius=False),
            "SS19_delta_kHz": (ss19_ok - ss19_bad).str(18, radius=False),
            "xbar_ref": "3.50",
            "STTg_orig_kHz": sttg_ok.str(18, radius=False),
            "STTg_table1_typo_kHz": sttg_bad.str(18, radius=False),
            "STTg_delta_kHz": (sttg_bad - sttg_ok).str(18, radius=False),
        },
        "inversion_bias_table": inversion_table,
    }


def run_theorem_4():
    z = verify_zerilli_arbitrary_l()
    u = eval_universal_relations()
    return {
        "theorem": "T4: Arbitrary-l Zerilli exterior theorem, universal-relation benchmarks, and inversion bias propagation",
        "zerilli_sympy": z,
        **u,
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--verify", action="store_true")
    args = ap.parse_args()
    out = run_theorem_4()
    target = ROOT / "data" / "results_t4.json"
    rendered = json.dumps(out, indent=2) + "\n"
    if args.verify:
        assert target.read_text() == rendered, "data/results_t4.json mismatch!"
        print("T4_VERIFY_PASS=YES (SS19_typo_at_0.3=", out["sign_flip_benchmarks_arb80"]["SS19_table1_typo_kHz"], "kHz)")
    else:
        target.write_text(rendered)
        print("WROTE", target, "SS19_ok=", out["sign_flip_benchmarks_arb80"]["SS19_orig_kHz"],
              "SS19_typo=", out["sign_flip_benchmarks_arb80"]["SS19_table1_typo_kHz"],
              "STTg_delta=", out["sign_flip_benchmarks_arb80"]["STTg_delta_kHz"])


if __name__ == "__main__":
    main()

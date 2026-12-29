#!/usr/bin/env python3
"""
36-test adversarial tamper, refusal, Revision-1 regression, and mathematical-invariant suite for PC-12796.
Every tamper mutation runs inside an isolated TemporaryDirectory copy so the
live repository is never modified.
"""
import argparse
import json
import os
import pathlib
import shutil
import subprocess
import sys
import tempfile

if not __debug__ or (os.environ.get("PYTHONOPTIMIZE", "0") not in ("", "0")):
    __import__("sys").stderr.write("ERROR: Python optimization (-O / PYTHONOPTIMIZE) is refused.\n")
    raise SystemExit(2)

ROOT = pathlib.Path(__file__).resolve().parent.parent


def run_cmd(cmd, cwd, env=None):
    e = os.environ.copy()
    e["PYTHONDONTWRITEBYTECODE"] = "1"
    e["PYTHONHASHSEED"] = "0"
    if env:
        e.update(env)
    return subprocess.run(cmd, cwd=cwd, env=e, capture_output=True, text=True, timeout=60)


def expect_fail(name, cmd, cwd, env=None, expected_rc=None):
    r = run_cmd(cmd, cwd=cwd, env=env)
    if r.returncode == 0:
        raise AssertionError(f"TAMPER_NOT_REJECTED [{name}]: command unexpectedly exited 0!")
    if expected_rc is not None and r.returncode != expected_rc:
        raise AssertionError(f"UNEXPECTED_RC [{name}]: got {r.returncode}, expected {expected_rc}!")
    return f"PASS {name} (rc={r.returncode})"


def make_copy(tmp):
    dst = pathlib.Path(tmp) / "repo"
    shutil.copytree(ROOT, dst, ignore=shutil.ignore_patterns(".git", "pns_qnm_solver"))
    return dst


def mutate_json(path, mut_fn):
    d = json.loads(path.read_text())
    mut_fn(d)
    path.write_text(json.dumps(d, indent=2) + "\n")


def run_suite():
    results = []

    # 1-7: Optimization flag refusals (-O and PYTHONOPTIMIZE=1)
    for idx, scr in enumerate([
        "src/prove_theorem_1.py",
        "src/prove_theorem_2.py",
        "src/prove_theorem_3.py",
        "src/prove_theorem_4.py",
        "src/prove_theorem_5.py",
        "src/audit_literature.py",
        "src/build_manifest.py",
    ], 1):
        results.append(expect_fail(f"T{idx:02d}_optO_{pathlib.Path(scr).stem}", [sys.executable, "-O", "-B", scr, "--verify"], ROOT, expected_rc=2))

    results.append(expect_fail("T08_PYTHONOPTIMIZE_env", [sys.executable, "-B", "src/prove_theorem_1.py", "--verify"], ROOT, {"PYTHONOPTIMIZE": "1"}, expected_rc=2))
    results.append(expect_fail("T09_verify_sh_PYTHONOPTIMIZE", ["bash", "verify.sh"], ROOT, {"PYTHONOPTIMIZE": "1"}, expected_rc=2))

    # 10-12: Manifest SHA-256 tamper & forbidden files & leak detection
    with tempfile.TemporaryDirectory() as td:
        c = make_copy(td)
        (c / "README.md").write_text((c / "README.md").read_text() + " ")
        results.append(expect_fail("T10_manifest_readme_byte_flip", [sys.executable, "-B", "src/build_manifest.py", "--verify"], c))

    with tempfile.TemporaryDirectory() as td:
        c = make_copy(td)
        (c / "dummy.pdf").write_bytes(b"%PDF-1.4")
        results.append(expect_fail("T11_forbidden_pdf_rejected", [sys.executable, "-B", "src/build_manifest.py", "--verify"], c))

    with tempfile.TemporaryDirectory() as td:
        c = make_copy(td)
        (c / "junk.pyc").write_bytes(b"\x00\x00")
        results.append(expect_fail("T12_forbidden_pyc_rejected", [sys.executable, "-B", "src/build_manifest.py", "--verify"], c))

    with tempfile.TemporaryDirectory() as td:
        c = make_copy(td)
        (c / "leak.txt").write_text("/" + "pscr" + "atch/sd/x/secret\n")
        results.append(expect_fail("T13_path_leak_rejected", [sys.executable, "-B", "src/build_manifest.py", "--verify"], c))

    with tempfile.TemporaryDirectory() as td:
        c = make_copy(td)
        (c / "tok.txt").write_text("gh" + "p_ABCDEFGHIJKLMNOPQRSTUVWXYZ123456\n")
        results.append(expect_fail("T14_token_leak_rejected", [sys.executable, "-B", "src/build_manifest.py", "--verify"], c))

    with tempfile.TemporaryDirectory() as td:
        c = make_copy(td)
        (c / "extra_untracked.txt").write_text("tamper\n")
        results.append(expect_fail("T15_extra_file_manifest_rejected", [sys.executable, "-B", "src/build_manifest.py", "--verify"], c))

    # 16-19: Theorem 1 mathematical & JSON tampers
    with tempfile.TemporaryDirectory() as td:
        c = make_copy(td)
        mutate_json(c / "data/results_t1.json", lambda d: d["sympy_residuals"].update({"caseA_minus_GR_O_C2": "3/70"}))
        results.append(expect_fail("T16_t1_wrong_OC2_coeff", [sys.executable, "-B", "src/prove_theorem_1.py", "--verify"], c))

    with tempfile.TemporaryDirectory() as td:
        c = make_copy(td)
        mutate_json(c / "data/pns_qnm_results.json", lambda d: d["max_baryonic_mass_G2_K100"]["CASE_A"].update({"ratio_to_GR": 0.50}))
        results.append(expect_fail("T17_t1_corrupt_caseA_mbmax", [sys.executable, "-B", "src/prove_theorem_1.py", "--verify"], c))

    with tempfile.TemporaryDirectory() as td:
        c = make_copy(td)
        mutate_json(c / "data/pns_qnm_results.json", lambda d: d["max_baryonic_mass_G2_K100"]["TOV_POT"].update({"ratio_to_GR": 0.99}))
        results.append(expect_fail("T18_t1_corrupt_tovpot_mbmax", [sys.executable, "-B", "src/prove_theorem_1.py", "--verify"], c))

    with tempfile.TemporaryDirectory() as td:
        c = make_copy(td)
        mutate_json(c / "data/results_t1.json", lambda d: d["sympy_residuals"].update({"tov_interior": "1"}))
        results.append(expect_fail("T19_t1_nonzero_tov_residual", [sys.executable, "-B", "src/prove_theorem_1.py", "--verify"], c))

    # 20-22: Theorem 2 tampers
    with tempfile.TemporaryDirectory() as td:
        c = make_copy(td)
        mutate_json(c / "data/results_t2.json", lambda d: d["kelvin_arb_80dps"][0].update({"bias_pct": 12.3}))
        results.append(expect_fail("T20_t2_wrong_kelvin_ratio", [sys.executable, "-B", "src/prove_theorem_2.py", "--verify"], c))

    with tempfile.TemporaryDirectory() as td:
        c = make_copy(td)
        mutate_json(c / "data/pns_qnm_results.json", lambda d: d["parametric_static_grid_Mb1p55"][0].update({"f_CA_Nhydro_no_dPhi_ablation_Hz": 100.0}))
        results.append(expect_fail("T21_t2_violate_rayleigh_ritz_ablation", [sys.executable, "-B", "src/prove_theorem_2.py", "--verify"], c))

    with tempfile.TemporaryDirectory() as td:
        c = make_copy(td)
        mutate_json(c / "data/pns_qnm_results.json", lambda d: d["newtonian_index_sweep"][-1].update({"ratio_cow_over_full": 1.0}))
        results.append(expect_fail("T22_t2_break_monotonicity", [sys.executable, "-B", "src/prove_theorem_2.py", "--verify"], c))

    # 23-24: Theorem 3 tampers
    with tempfile.TemporaryDirectory() as td:
        c = make_copy(td)
        mutate_json(c / "data/results_t3.json", lambda d: d["mjm2013_p10_benchmark"].update({"M15_vs_G15_pct": 5.0}))
        results.append(expect_fail("T23_t3_wrong_M15_bias", [sys.executable, "-B", "src/prove_theorem_3.py", "--verify"], c))

    with tempfile.TemporaryDirectory() as td:
        c = make_copy(td)
        mutate_json(c / "data/results_t3.json", lambda d: d["sympy"].update({"avoided_crossing_min_gap": "|V|"}))
        results.append(expect_fail("T24_t3_wrong_gap_formula", [sys.executable, "-B", "src/prove_theorem_3.py", "--verify"], c))

    # 25-26: Theorem 4 tampers
    with tempfile.TemporaryDirectory() as td:
        c = make_copy(td)
        mutate_json(c / "data/results_t4.json", lambda d: d["sign_flip_benchmarks_arb80"].update({"SS19_table1_typo_kHz": "1.398451"}))
        results.append(expect_fail("T25_t4_hide_SS19_sign_flip", [sys.executable, "-B", "src/prove_theorem_4.py", "--verify"], c))

    with tempfile.TemporaryDirectory() as td:
        c = make_copy(td)
        mutate_json(c / "data/results_t4.json", lambda d: d["zerilli_sympy"].update({"H0_from_H1_minus_H0_alg": "1"}))
        results.append(expect_fail("T26_t4_corrupt_zerilli_id", [sys.executable, "-B", "src/prove_theorem_4.py", "--verify"], c))

    # 27-28: Theorem 5 tampers
    with tempfile.TemporaryDirectory() as td:
        c = make_copy(td)
        mutate_json(c / "data/legacy_archive_summary.json", lambda d: d.update({"total_rows": 999}))
        results.append(expect_fail("T27_t5_corrupt_legacy_rows", [sys.executable, "-B", "src/prove_theorem_5.py", "--verify"], c))

    with tempfile.TemporaryDirectory() as td:
        c = make_copy(td)
        mutate_json(c / "data/results_t5.json", lambda d: d["cramer_rao_sympy"]["unit_scaling_SNR1_T1s_f1kHz"].update({"bias_over_sigma_per_unit_eps_f": 1.0}))
        results.append(expect_fail("T28_t5_corrupt_crb_unit_scaling", [sys.executable, "-B", "src/prove_theorem_5.py", "--verify"], c))

    # 29-30: Audit & catalog tampers
    with tempfile.TemporaryDirectory() as td:
        c = make_copy(td)
        mutate_json(c / "data/audit_report.json", lambda d: d["checked_by_calculation"][0].update({"flagged": False}))
        results.append(expect_fail("T29_audit_suppress_AUD01_flag", [sys.executable, "-B", "src/audit_literature.py", "--verify"], c))

    with tempfile.TemporaryDirectory() as td:
        c = make_copy(td)
        mutate_json(c / "data/literature_catalog.json", lambda d: d.update({"n_papers": 10}))
        results.append(expect_fail("T30_audit_drop_papers_count", [sys.executable, "-B", "src/audit_literature.py", "--verify"], c))

    # 31-36: Revision-1 regression tests (Marek+2006 Eqs. 6-7 & no unsourced t_pb time series)
    with tempfile.TemporaryDirectory() as td:
        c = make_copy(td)
        mutate_json(c / "data/pns_qnm_results.json", lambda d: d.update({"pns_contraction_track": []}))
        results.append(expect_fail("T31_rev1_reintroduce_t_pb_track", [sys.executable, "-B", "src/prove_theorem_2.py", "--verify"], c))

    with tempfile.TemporaryDirectory() as td:
        c = make_copy(td)
        mutate_json(c / "data/pns_qnm_results.json", lambda d: d["parametric_static_grid_Mb1p55"][0].update({"t_pb_s": 0.1}))
        results.append(expect_fail("T32_rev1_reintroduce_t_pb_key", [sys.executable, "-B", "src/prove_theorem_2.py", "--verify"], c))

    with tempfile.TemporaryDirectory() as td:
        c = make_copy(td)
        mutate_json(c / "data/results_t5.json", lambda d: d.update({"is_simulation_detectability_claim": True}))
        results.append(expect_fail("T33_rev1_t5_detectability_claim_flag", [sys.executable, "-B", "src/prove_theorem_5.py", "--verify"], c))

    with tempfile.TemporaryDirectory() as td:
        c = make_copy(td)
        mutate_json(c / "data/pns_qnm_results.json", lambda d: d["gr_compactness_sweep_G2_K100"][0].update({"f_CA_Nhydro_Hz": 500.0}))
        results.append(expect_fail("T34_rev1_CA_Nhydro_below_enth", [sys.executable, "-B", "src/prove_theorem_2.py", "--verify"], c))

    with tempfile.TemporaryDirectory() as td:
        c = make_copy(td)
        mutate_json(c / "data/results_t2.json", lambda d: d["effective_potential_interpretation"].update({"lapse_factor_justified_for_raw_sim_waveforms": True}))
        results.append(expect_fail("T35_rev1_lapse_justified_flipped", [sys.executable, "-B", "src/prove_theorem_2.py", "--verify"], c))

    with tempfile.TemporaryDirectory() as td:
        c = make_copy(td)
        mutate_json(c / "data/audit_report.json", lambda d: d["checked_by_calculation"][4].update({"flagged": not d["checked_by_calculation"][4]["flagged"]}))
        results.append(expect_fail("T36_rev1_AUD05_flag_tampered", [sys.executable, "-B", "src/audit_literature.py", "--verify"], c))

    for line in results:
        print(line)
    print(f"TAMPER_SUITE_PASS={len(results)}/{len(results)}")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--verify", action="store_true")
    _ = ap.parse_args()
    run_suite()


if __name__ == "__main__":
    main()

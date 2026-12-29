#!/usr/bin/env bash
set -euo pipefail

export PYTHONDONTWRITEBYTECODE=1
export PYTHONHASHSEED=0
export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1

# Refuse PYTHONOPTIMIZE mode
if [ "${PYTHONOPTIMIZE:-0}" != "0" ] && [ -n "${PYTHONOPTIMIZE:-}" ]; then
  echo "ERROR: PYTHONOPTIMIZE is refused by verify.sh" >&2
  exit 2
fi

echo "=== PC-12796 VERIFICATION ==="
echo "[1/10] Manifest SHA-256 & forbidden-file/leak check"
python3 -B src/build_manifest.py --verify

echo "[2/10] Compile zero-dependency ISO C++17 QNM solver (-Werror)"
g++ -std=c++17 -O2 -Wall -Wextra -Wpedantic -Werror src/pns_qnm_solver.cpp -o src/pns_qnm_solver
echo "CPP17_COMPILE_OK"

echo "[3/10] Replay C++17 QNM solver & assert byte-identical output"
TMP_CPP="$(mktemp)"
trap 'rm -f "$TMP_CPP"' EXIT
./src/pns_qnm_solver "$TMP_CPP"
cmp -s "$TMP_CPP" data/pns_qnm_results.json
echo "CPP17_REPLAY_BYTE_IDENTICAL=YES"

echo "[4/10] 60-dps dual-number linearized Einstein & Cowling certification"
python3 -B src/certify_ld85_equations.py --verify

echo "[5/10] Theorem 1 (Schwarzschild interior, Buchdahl, Case A O(C^2) cancellation, Mb_max)"
python3 -B src/prove_theorem_1.py --verify

echo "[6/10] Theorem 2 (Kelvin arbitrary-l, Rayleigh-Ritz, Marek+2006 Eqs. 6-7 CA_Nhydro, Python vs C++17)"
python3 -B src/prove_theorem_2.py --verify

echo "[7/10] Theorem 3 (MJM 2013 GR Brunt-Vaisala, isotropic CFC, 2x2 avoided crossing / LZ)"
python3 -B src/prove_theorem_3.py --verify

echo "[8/10] Theorem 4 (Arbitrary-l Zerilli identity, universal relations, Table 1 sign flips)"
python3 -B src/prove_theorem_4.py --verify

echo "[9/10] Theorem 5 + dynamic 27-PDF primary-source literature audit"
python3 -B src/prove_theorem_5.py --verify
python3 -B src/audit_literature.py --verify

echo "[10/10] 36-test adversarial tamper, refusal & Revision-1 regression suite"
python3 -B src/tamper_suite.py --verify

PYC_COUNT="$(python3 -B -c 'import os; print(sum(1 for r,d,fs in os.walk(".") if ".git" not in r.split(os.sep) for f in fs if f.endswith((".pyc",".pyo"))))')"
echo "PYC_COUNT=${PYC_COUNT}"
test "$PYC_COUNT" -eq 0
echo "VERIFY_ALL_PASS=YES"

#!/usr/bin/env bash
# Negative control: mutate a theorem in a temporary Lean file to a strictly false
# inequality and verify that Lean rejects it.
# Author: Nima Sahraneshinsamani
set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
TMP_FILE="$(mktemp /tmp/ie20_neg_control_XXXXXX.lean)"
trap 'rm -f "$TMP_FILE"' EXIT

cat > "$TMP_FILE" <<'EOF'
import Challenge
import Proof.BinomialSieve

-- Strictly false mutation: at r = 1, x = 1/2, (1 - F_1(1/2))^4 = (1/2)^4 = 1/16 > 1/20.
theorem false_binomial_sieve_mutation :
    ∀ (r : ℕ) (x : ℝ), (1 / 2 : ℝ) ≤ x → x ≤ 1 →
      0 ≤ 1 - IE20.binomialSieve r x ∧
      (1 - IE20.binomialSieve r x) ^ 4 ≤ (1 / 20 : ℝ) ^ r := by
  exact IE20.Proof.binomial_sieve_defect_pow4
EOF

cd "$ROOT"
if lake env lean "$TMP_FILE" >/dev/null 2>&1; then
  echo "FAIL: Negative control unexpectedly succeeded!"
  exit 1
else
  echo "PASS: Negative control rejected the strictly false mutation as expected."
fi

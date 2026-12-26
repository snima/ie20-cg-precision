#!/usr/bin/env python3
"""Boundary, hygiene, and axiom checker for the IE-20 Lean 4 package.
Author: Nima Sahraneshinsamani
"""
from __future__ import annotations

import pathlib
import re
import subprocess
import sys

ROOT = pathlib.Path(__file__).resolve().parent.parent
ALLOWED_AXIOMS = {"propext", "Classical.choice", "Quot.sound"}
FORBIDDEN_PATTERNS = [
    r"\bsorry\b",
    r"\badmit\b",
    r"^\s*axiom\b",
    r"\bunsafe\b",
    r"\bimplemented_by\b",
    r"\bextern\b",
]
EXPECTED_THEOREMS = [
    "IE20.binomial_sieve_defect_pow4",
    "IE20.binomial_sieve_defect_rpow",
    "IE20.binomial_sieve_l1_bound",
    "IE20.doob_dirichlet_identity",
    "IE20.doob_sturm_liouville_telescope",
    "IE20.xae_split_second_derivative",
]


def strip_comments(text: str) -> str:
    text = re.sub(r"/-.*?-/", "", text, flags=re.S)
    text = re.sub(r"--.*", "", text)
    return text


def check_challenge_imports() -> None:
    challenge = (ROOT / "Challenge.lean").read_text(encoding="utf-8")
    imports = re.findall(r"^\s*import\s+(\S+)", strip_comments(challenge), flags=re.M)
    if imports != ["Mathlib"]:
        sys.exit(f"FAIL: Challenge.lean imports must be ['Mathlib'], got {imports}")
    print("PASS: Challenge.lean imports only Mathlib.")


def check_forbidden_tokens() -> None:
    lean_files = [ROOT / "Challenge.lean", ROOT / "Solution.lean"] + sorted((ROOT / "Proof").glob("*.lean"))
    for path in lean_files:
        cleaned = strip_comments(path.read_text(encoding="utf-8"))
        for pat in FORBIDDEN_PATTERNS:
            if re.search(pat, cleaned, flags=re.M):
                sys.exit(f"FAIL: Forbidden token matching {pat!r} found in {path.relative_to(ROOT)}")
    print(f"PASS: Zero forbidden tokens across {len(lean_files)} Lean files.")


def check_build_and_axioms() -> None:
    proc = subprocess.run(
        ["lake", "build"],
        cwd=ROOT,
        capture_output=True,
        text=True,
        check=False,
    )
    output = proc.stdout + "\n" + proc.stderr
    if proc.returncode != 0:
        sys.exit(f"FAIL: `lake build` exited with {proc.returncode}:\n{output}")

    # Re-run `lake env lean Solution.lean` so #print axioms always prints even on cached builds.
    proc2 = subprocess.run(
        ["lake", "env", "lean", "Solution.lean"],
        cwd=ROOT,
        capture_output=True,
        text=True,
        check=False,
    )
    out2 = proc2.stdout + "\n" + proc2.stderr
    if proc2.returncode != 0:
        sys.exit(f"FAIL: `lake env lean Solution.lean` exited with {proc2.returncode}:\n{out2}")

    found = {}
    for m in re.finditer(r"'([^']+)' depends on axioms: \[([^\]]*)\]", out2):
        name = m.group(1)
        axioms = {a.strip() for a in m.group(2).split(",") if a.strip()}
        found[name] = axioms

    for thm in EXPECTED_THEOREMS:
        if thm not in found:
            sys.exit(f"FAIL: Missing #print axioms line for {thm}")
        extra = found[thm] - ALLOWED_AXIOMS
        if extra:
            sys.exit(f"FAIL: {thm} uses disallowed axioms: {sorted(extra)}")
    print(f"PASS: All {len(EXPECTED_THEOREMS)} theorems verified with standard axioms only {sorted(ALLOWED_AXIOMS)}.")


def main() -> None:
    check_challenge_imports()
    check_forbidden_tokens()
    check_build_and_axioms()
    print("ALL BOUNDARY AND AXIOM CHECKS PASSED.")


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""Quick pure-stdlib verification runner for both #1 CurveSmash BN254 submissions."""

import json
import pathlib
import shutil
import subprocess
import sys

ROOT = pathlib.Path(__file__).resolve().parent

PACKAGES = [
    (
        "bn254-gt-dlp",
        ROOT / "bn254-gt-dlp" / "bn254-c6-tgcsr-v138-gt",
        "74.741203441",
    ),
    (
        "bn254-pairing-inversion",
        ROOT / "bn254-pairing-inversion" / "bn254-c6-tgcsr-v127-pi",
        "74.754316795",
    ),
]


def run_audit(pkg_dir: pathlib.Path, payload: dict) -> dict:
    proc = subprocess.run(
        [sys.executable, "audit_bn_cm.py"],
        cwd=pkg_dir,
        input=json.dumps(payload),
        text=True,
        capture_output=True,
        check=False,
    )
    shutil.rmtree(pkg_dir / "__pycache__", ignore_errors=True)
    if proc.returncode != 0:
        raise RuntimeError(
            f"audit_bn_cm.py failed in {pkg_dir.name} for {payload}:\n{proc.stdout}\n{proc.stderr}"
        )
    return json.loads(proc.stdout)


def main() -> int:
    for track, pkg_dir, expected_claim in PACKAGES:
        print(f"=== Verifying {track} ({pkg_dir.name}) ===")
        default_out = run_audit(pkg_dir, {})
        claim_decl = default_out["ledger"]["claim_decl"]
        assert default_out["all_ok"] is True, f"Default 25 checks failed for {track}"
        assert claim_decl == expected_claim, f"Expected {expected_claim}, got {claim_decl}"
        print(f"  [OK] default (25/25 checks): E[W] <= 2^{claim_decl} units")

        for payload in (
            {"part": "kernels"},
            {"part": "desc_b2", "which": "core"},
            {"part": "diagnostics"},
        ):
            out = run_audit(pkg_dir, payload)
            assert out["all_ok"] is True, f"Part {payload} failed for {track}"
            print(f"  [OK] {json.dumps(payload)}: all_ok=True ({out.get('elapsed_s')}s)")

    print("\nAll CurveSmash BN254 #1 verifications passed.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

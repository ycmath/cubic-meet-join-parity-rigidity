"""Unified verification orchestrator for the anonymous computational supplement."""

from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path
import sys
import time

import contraction
import four_face_cert
import stability_cert

EXPECTED_TRACKED_FILES = (
    "README.md",
    "contraction.py",
    "four_face_cert.py",
    "report.json",
    "stability_cert.py",
    "verify.py",
)


def sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def build_report() -> dict[str, object]:
    c_res = contraction.run_checks()
    f_res = four_face_cert.run_checks()
    s_res = stability_cert.run_checks()
    total = int(c_res["checks_executed"]) + int(f_res["checks_executed"]) + int(s_res["checks_executed"])
    all_ok = bool(c_res.get("pass") and f_res.get("pass") and s_res.get("pass"))
    if not all_ok:
        raise RuntimeError("One or more verification modules did not pass.")
    return {
        "all_checks_passed": True,
        "modules": {
            "contraction": c_res,
            "four_face_cert": f_res,
            "stability_cert": s_res,
        },
        "python_min_supported": "3.10",
        "schema": "parity_rigidity_supplement.v1",
        "total_checks_executed": total,
    }


def serialize_report(report: dict[str, object]) -> bytes:
    return (json.dumps(report, indent=2, sort_keys=True) + "\n").encode("utf-8")


def _format_sha256sums(base_dir: Path) -> bytes:
    sum_lines = []
    for fname in sorted(EXPECTED_TRACKED_FILES):
        fpath = base_dir / fname
        if not fpath.is_file():
            raise RuntimeError(f"Tracked file missing: {fname}")
        raw_file = fpath.read_bytes()
        if b"\r" in raw_file:
            raise RuntimeError(f"Tracked file contains CRLF: {fname}")
        sum_lines.append(f"{sha256_bytes(raw_file)}  {fname}\n")
    return "".join(sum_lines).encode("utf-8")


def verify_sha256sums(base_dir: Path) -> None:
    sums_path = base_dir / "SHA256SUMS"
    if not sums_path.is_file():
        raise RuntimeError("Missing SHA256SUMS file.")
    raw_sums = sums_path.read_bytes()
    if b"\r" in raw_sums:
        raise RuntimeError("SHA256SUMS contains CRLF line endings.")
    if not raw_sums.endswith(b"\n"):
        raise RuntimeError("SHA256SUMS missing trailing LF newline.")
    text_sums = raw_sums.decode("utf-8")
    raw_lines = text_sums[:-1].split("\n")
    if len(raw_lines) != len(EXPECTED_TRACKED_FILES):
        raise RuntimeError(
            f"SHA256SUMS line count mismatch: {len(raw_lines)} != {len(EXPECTED_TRACKED_FILES)}"
        )
    expected_order = sorted(EXPECTED_TRACKED_FILES)
    seen: dict[str, str] = {}
    for idx, line in enumerate(raw_lines):
        if not line or line != line.strip():
            raise RuntimeError(f"Blank or padded line in SHA256SUMS at line {idx + 1}: {line!r}")
        parts = line.split("  ")
        if len(parts) != 2 or len(parts[0]) != 64 or any(c not in "0123456789abcdef" for c in parts[0]):
            raise RuntimeError(f"Malformed SHA256SUMS entry: {line!r}")
        digest, fname = parts
        if fname != expected_order[idx]:
            raise RuntimeError(
                f"SHA256SUMS canonical ordering mismatch at line {idx + 1}: {fname!r} != {expected_order[idx]!r}"
            )
        if fname in seen:
            raise RuntimeError(f"Duplicate SHA256SUMS entry: {fname}")
        seen[fname] = digest
    canonical_bytes = _format_sha256sums(base_dir)
    for fname, expected_digest in seen.items():
        actual_digest = sha256_bytes((base_dir / fname).read_bytes())
        if actual_digest != expected_digest:
            raise RuntimeError(f"SHA256 mismatch for {fname}: {actual_digest} != {expected_digest}")
    if raw_sums != canonical_bytes:
        raise RuntimeError("SHA256SUMS is not byte-identical to canonical sorted checksum manifest.")


def write_outputs(base_dir: Path, report_bytes: bytes) -> None:
    for fname in EXPECTED_TRACKED_FILES:
        if fname != "report.json" and not (base_dir / fname).is_file():
            raise RuntimeError(f"Cannot write SHA256SUMS: missing {fname}")
    report_path = base_dir / "report.json"
    report_path.write_bytes(report_bytes)
    sums_path = base_dir / "SHA256SUMS"
    sums_path.write_bytes(_format_sha256sums(base_dir))


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Verify computational certificates and match deterministic report.json and SHA256SUMS."
    )
    group = parser.add_mutually_exclusive_group()
    group.add_argument(
        "--check-report",
        action="store_true",
        help="Read-only verification against report.json and SHA256SUMS (default).",
    )
    group.add_argument(
        "--write-report",
        action="store_true",
        help="Regenerate deterministic report.json and SHA256SUMS.",
    )
    return parser.parse_args(argv)


def main(argv: list[str] | None = None) -> int:
    if sys.flags.optimize or not __debug__:
        sys.stderr.write("ERROR: verify.py must run without Python -O optimization.\n")
        return 2
    if sys.version_info < (3, 10):
        sys.stderr.write("ERROR: Python >= 3.10 is required.\n")
        return 2

    args = parse_args(argv)
    base_dir = Path(__file__).resolve().parent
    t0 = time.perf_counter()

    if args.write_report:
        report = build_report()
        report_bytes = serialize_report(report)
        write_outputs(base_dir, report_bytes)
        verify_sha256sums(base_dir)
        elapsed = time.perf_counter() - t0
        print(
            f"WROTE report.json and SHA256SUMS: PASS "
            f"(checks={report['total_checks_executed']}, elapsed={elapsed:.2f}s)"
        )
        return 0

    try:
        verify_sha256sums(base_dir)
        report_path = base_dir / "report.json"
        existing_bytes = report_path.read_bytes()
        report = build_report()
        expected_bytes = serialize_report(report)
        if existing_bytes != expected_bytes:
            raise RuntimeError("report.json differs from freshly computed deterministic output.")
    except Exception as exc:
        sys.stderr.write(f"FAIL: {exc}\n")
        return 1

    elapsed = time.perf_counter() - t0
    print(
        f"CHECK-REPORT: PASS "
        f"(checks={report['total_checks_executed']}, elapsed={elapsed:.2f}s)"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

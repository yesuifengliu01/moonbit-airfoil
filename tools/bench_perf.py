#!/usr/bin/env python3
"""Measure 5-run median end-to-end Release wall-clock timings of `examples/public_consumer`
across JS, Wasm-GC, and Native backends."""

from __future__ import annotations

import argparse
import json
import os
import statistics
import subprocess
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def artifact_cmd(target: str) -> list[str]:
    if target == "js":
        art = ROOT / "_build" / "js" / "release" / "build" / "examples" / "public_consumer" / "public_consumer.js"
        if not art.is_file():
            raise FileNotFoundError(f"Missing JS release artifact {art}; run `moon build --target js --release --deny-warn`")
        return ["node", str(art)]
    if target == "wasm-gc":
        art = ROOT / "_build" / "wasm-gc" / "release" / "build" / "examples" / "public_consumer" / "public_consumer.wasm"
        if not art.is_file():
            raise FileNotFoundError(f"Missing Wasm-GC release artifact {art}; run `moon build --target wasm-gc --release --deny-warn`")
        return ["moonrun", str(art)]
    if target == "native":
        base = ROOT / "_build" / "native" / "release" / "build" / "examples" / "public_consumer"
        candidates = [base / "public_consumer.exe", base / "public_consumer"] if os.name == "nt" else [base / "public_consumer", base / "public_consumer.exe"]
        for cand in candidates:
            if cand.is_file():
                return [str(cand)]
        raise FileNotFoundError(f"Missing Native release artifact in {base}; run `moon build --target native --release --deny-warn`")
    raise ValueError(f"Unknown target: {target}")


def run_once(cmd: list[str]) -> tuple[float, int]:
    t0 = time.perf_counter()
    proc = subprocess.run(
        cmd,
        cwd=str(ROOT),
        check=True,
        capture_output=True,
        text=True,
        encoding="utf-8",
        timeout=60,
    )
    elapsed_ms = (time.perf_counter() - t0) * 1000.0
    payload = json.loads(proc.stdout)
    if payload.get("all_audits_passed") is not True:
        raise RuntimeError(f"Benchmark payload failed audits for {cmd}")
    return elapsed_ms, len(payload)


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--runs", type=int, default=5, help="Number of timed runs per target (default: 5)")
    parser.add_argument("--json", action="store_true", help="Emit JSON summary")
    args = parser.parse_args()
    if args.runs < 1:
        raise SystemExit("--runs must be >= 1")

    summary: dict[str, dict[str, float | list[float]]] = {}
    fields = 0
    if not args.json:
        print(
            f"Release end-to-end benchmark: examples/public_consumer "
            f"(full 37-field aerodynamic suite, 1 warmup + median of {args.runs} runs)"
        )

    for target in ("js", "wasm-gc", "native"):
        cmd = artifact_cmd(target)
        # Warmup run
        _, fields = run_once(cmd)
        times_ms: list[float] = []
        for _ in range(args.runs):
            elapsed, _ = run_once(cmd)
            times_ms.append(elapsed)
        med = statistics.median(times_ms)
        mn = min(times_ms)
        mx = max(times_ms)
        mean = statistics.mean(times_ms)
        summary[target] = {
            "median_ms": round(med, 2),
            "min_ms": round(mn, 2),
            "max_ms": round(mx, 2),
            "mean_ms": round(mean, 2),
            "samples_ms": [round(t, 2) for t in times_ms],
        }
        if not args.json:
            print(
                f"  {target:7s}: median = {med:7.2f} ms "
                f"(min = {mn:7.2f} ms, max = {mx:7.2f} ms, mean = {mean:7.2f} ms)"
            )

    if args.json:
        print(
            json.dumps(
                {
                    "workload": "examples/public_consumer",
                    "fields_verified": fields,
                    "runs": args.runs,
                    "targets": summary,
                },
                indent=2,
            )
        )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

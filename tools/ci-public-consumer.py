#!/usr/bin/env python3
"""Build and run a standalone external public-package consumer (`examples/public_consumer`)
inside an isolated `moon work` workspace across JS, Wasm-GC, and Native backends."""

from __future__ import annotations

import json
import os
import re
import shutil
import subprocess
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SKIP = {"_build", ".git", ".mooncakes", ".repos", "__pycache__", "node_modules"}


def read_module_id() -> tuple[str, str]:
    manifest = (ROOT / "moon.mod").read_text(encoding="utf-8")
    name_m = re.search(r'(?m)^name\s*=\s*"([^"]+)"\s*$', manifest)
    ver_m = re.search(r'(?m)^version\s*=\s*"([^"]+)"\s*$', manifest)
    if name_m is None or ver_m is None:
        raise RuntimeError("Cannot parse name/version from moon.mod")
    return name_m.group(1), ver_m.group(1)


def copy_tree(src: Path, dst: Path) -> None:
    def ignore(_directory, names):
        return [n for n in names if n in SKIP]

    shutil.copytree(src, dst, ignore=ignore)


def run_cmd(cmd: list[str], cwd: Path, env: dict[str, str]) -> str:
    proc = subprocess.run(
        cmd,
        cwd=str(cwd),
        env=env,
        capture_output=True,
        text=True,
        encoding="utf-8",
        errors="replace",
        timeout=180,
    )
    if proc.returncode != 0:
        raise RuntimeError(
            f"Command {cmd} failed ({proc.returncode}):\nSTDOUT:\n{proc.stdout}\nSTDERR:\n{proc.stderr}"
        )
    return proc.stdout


def main() -> int:
    mod_name, mod_ver = read_module_id()
    with tempfile.TemporaryDirectory(prefix="airfoil-pub-consumer-") as td:
        ws = Path(td)
        product = ws / "product"
        receiver = ws / "receiver"
        copy_tree(ROOT, product)

        nested = product / "examples" / "public_consumer"
        if nested.exists():
            shutil.rmtree(nested)

        receiver.mkdir(parents=True)
        (receiver / "moon.mod").write_text(
            f'name = "example/airfoil-public-consumer"\n\n'
            f'version = "0.1.0"\n\n'
            f'license = "Apache-2.0"\n\n'
            f'import {{\n  "{mod_name}@{mod_ver}",\n}}\n',
            encoding="utf-8",
        )
        shutil.copyfile(ROOT / "examples" / "public_consumer" / "moon.pkg", receiver / "moon.pkg")
        shutil.copyfile(ROOT / "examples" / "public_consumer" / "main.mbt", receiver / "main.mbt")

        env = os.environ.copy()
        run_cmd(["moon", "work", "init", "./product", "./receiver"], ws, env)
        env["MOON_WORK"] = str((ws / "moon.work").resolve())

        results: dict[str, dict] = {}
        for target in ("js", "wasm-gc", "native"):
            run_cmd(
                ["moon", "-C", str(receiver), "check", "--target", target, "--deny-warn"],
                ws,
                env,
            )
            out = run_cmd(
                ["moon", "-C", str(receiver), "run", ".", "--target", target],
                ws,
                env,
            )
            lines = [ln.strip() for ln in out.splitlines() if ln.strip().startswith("{")]
            assert lines, f"No JSON output from public_consumer on {target}:\n{out}"
            payload = json.loads(lines[-1])
            assert payload["selig_roundtrip"] is True, payload
            assert payload["lednicer_roundtrip"] is True, payload
            assert payload["all_audits_passed"] is True, payload
            assert 0.60 < payload["naca2412_cl"] < 0.80, payload["naca2412_cl"]
            assert payload["multi_slotted_cl"] > 2.0, payload["multi_slotted_cl"]
            assert payload["ground_effect_ratio"] > 1.08, payload["ground_effect_ratio"]
            assert payload["cst_fit_rms"] < 5e-4, payload["cst_fit_rms"]
            assert payload["inverse_cp_reduction"] > 20.0, payload["inverse_cp_reduction"]
            assert abs(payload["wing3d_elliptic_oswald"] - 1.0) < 1e-11, payload["wing3d_elliptic_oswald"]
            assert 0.0 <= payload["mc_yield_rate"] <= 1.0, payload["mc_yield_rate"]
            results[target] = payload
            print(
                f"  PASS public_consumer [{target:7s}] | fields={len(payload)} "
                f"| naca2412_cl={payload['naca2412_cl']:.6f} "
                f"| multi_cl={payload['multi_slotted_cl']:.4f} "
                f"| inv_cp_red={payload['inverse_cp_reduction']:.2f}x "
                f"| audits=OK"
            )

        base = results["js"]
        max_rel_diff = 0.0
        for target in ("wasm-gc", "native"):
            cur = results[target]
            assert set(cur.keys()) == set(base.keys())
            for key, val in base.items():
                if isinstance(val, (int, float)) and not isinstance(val, bool):
                    diff = abs(val - cur[key])
                    rel = diff / max(1.0, abs(val))
                    max_rel_diff = max(max_rel_diff, rel)
                    if key == "inverse_cp_reduction":
                        assert rel < 1e-9, (target, key, val, cur[key], rel)
                    else:
                        assert diff < 1e-11, (target, key, val, cur[key], diff)
                else:
                    assert cur[key] == val, (target, key, val, cur[key])

    print(
        f"PASS Standalone external consumer ({mod_name}@{mod_ver}) verified across "
        f"JS, Wasm-GC, and Native ({len(base)} fields, max_rel_diff={max_rel_diff:.2e})"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

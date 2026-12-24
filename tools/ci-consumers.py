"""Real-process Node.js CLI consumer verification gate for MoonBit Airfoil."""

import json
import pathlib
import shutil
import subprocess
import tempfile


ROOT = pathlib.Path(__file__).resolve().parents[1]
CLI = ["node", str(ROOT / "tools" / "airfoil.cjs")]
invocations = 0


def run(args: list[str], expected_exit: int, cwd: pathlib.Path = ROOT, stdin_bytes: bytes | None = None):
    global invocations
    invocations += 1
    proc = subprocess.run(
        CLI + args,
        cwd=cwd,
        input=stdin_bytes,
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        timeout=60,
    )
    assert proc.returncode == expected_exit, (
        args,
        proc.returncode,
        expected_exit,
        proc.stderr.decode("utf-8", "replace"),
        proc.stdout.decode("utf-8", "replace")[:300],
    )
    return proc


def main() -> None:
    tmp = pathlib.Path(tempfile.mkdtemp(prefix="airfoil-cli-", dir=ROOT / "_build"))
    try:
        # 1. Source-only --help works with no compiled _build directory present
        isolated = tmp / "source-only" / "tools" / "airfoil.cjs"
        isolated.parent.mkdir(parents=True)
        shutil.copyfile(ROOT / "tools" / "airfoil.cjs", isolated)
        p = subprocess.run(["node", str(isolated), "--help"], stdout=subprocess.PIPE, stderr=subprocess.PIPE, timeout=30)
        assert p.returncode == 0 and not p.stderr and b"moon build --target js --release" in p.stdout

        # 2. List all 15 built-in benchmarks
        p = run(["benchmarks"], 0)
        b = json.loads(p.stdout)
        assert b["ok"] is True and "naca2412" in b["benchmarks"] and "cst_supercritical" in b["benchmarks"]
        assert len(b["benchmarks"]) == 15

        # 3. Validate Selig & Lednicer .dat files
        p = run(["validate", str(ROOT / "examples" / "naca2412.dat")], 0)
        v1 = json.loads(p.stdout)
        assert v1["ok"] is True and v1["source_kind"] == "selig_dat" and v1["validation"]["valid"] is True

        p = run(["validate", str(ROOT / "examples" / "naca0012_lednicer.dat")], 0)
        v2 = json.loads(p.stdout)
        assert v2["ok"] is True and v2["source_kind"] == "lednicer_dat" and v2["validation"]["valid"] is True

        # 4. Single-point viscous analyze (Drela e^N & Michel) with --audit-gate and --stdin parity
        p = run(["analyze", str(ROOT / "examples" / "naca2412.dat"), "--alpha", "4", "--re", "1000000", "--ncrit", "9", "--transition", "en", "--audit-gate"], 0)
        a1 = json.loads(p.stdout)
        assert a1["ok"] is True and a1["audit"]["all_passed"] is True and a1["wake_cd"] > 0.004
        assert 0.55 < a1["result"]["cl"] < 0.80 and 0.004 < a1["result"]["cd"] < 0.015

        dat_bytes = (ROOT / "examples" / "naca2412.dat").read_bytes()
        p = run(["analyze", "-", "--stdin", "--alpha", "4", "--re", "1000000", "--ncrit", "9", "--transition", "en", "--audit-gate"], 0, stdin_bytes=dat_bytes)
        assert json.loads(p.stdout) == a1

        p = run(["analyze", "naca0012", "--alpha", "0", "--re", "2000000", "--transition", "michel", "--audit-gate"], 0)
        am = json.loads(p.stdout)
        assert am["ok"] is True and am["audit"]["all_passed"] is True

        # 5. Compressible Mach=0.5 Karman-Tsien inviscid solve
        p = run(["analyze", "naca2412", "--alpha", "4", "--inviscid", "--mach", "0.5", "--comp", "karman_tsien", "--audit-gate"], 0)
        ak = json.loads(p.stdout)
        assert ak["ok"] is True and ak["audit"]["all_passed"] is True and ak["result"]["cl"] > 0.85

        # 6. Polar sweep and XFOIL .pol export
        p = run(["polar", "naca2412", "--alpha-start", "-2", "--alpha-end", "6", "--alpha-step", "2", "--re", "1000000"], 0)
        pol = json.loads(p.stdout)
        assert pol["ok"] is True and len(pol["polar"]["points"]) == 5 and pol["polar"]["ld_max"] > 50.0

        p = run(["xfoil-pol", "naca2412", "--alpha-start", "0", "--alpha-end", "4", "--alpha-step", "2"], 0)
        assert b"Top_Xtr" in p.stdout and b"NACA 2412" in p.stdout

        # 7. Inverse fixed-CL solve
        p = run(["cl", "naca2412", "--target-cl", "0.5", "--re", "1000000", "--audit-gate"], 0)
        cl_p = json.loads(p.stdout)
        assert cl_p["ok"] is True and abs(cl_p["result"]["cl"] - 0.5) < 5e-4

        # 8. Regression diff gate: pass (exit 0) and flap change fail (exit 3)
        p = run(["diff", "naca2412", "naca2412", "--alpha-start", "0", "--alpha-end", "4", "--alpha-step", "2"], 0)
        assert json.loads(p.stdout)["diff"]["passed"] is True

        p = run(["diff", "naca2412", "naca2412", "--flap-deg", "10", "--alpha-start", "0", "--alpha-end", "4", "--alpha-step", "2", "--tol-cl", "0.05"], 3)
        assert json.loads(p.stdout)["diff"]["passed"] is False

        # 9. Multi-element 2-body slotted flap and 3-body slat+main+flap
        p = run(["multi", "slotted_flap", "--alpha", "4", "--flap-deg", "22", "--re", "2000000"], 0)
        m2 = json.loads(p.stdout)
        assert m2["ok"] is True and len(m2["result"]["elements"]) == 2 and m2["result"]["cl_total"] > 1.8

        p = run(["multi", "three_body", "--alpha", "6", "--inviscid"], 0)
        m3 = json.loads(p.stdout)
        assert m3["ok"] is True and len(m3["result"]["elements"]) == 3 and m3["result"]["cl_total"] > 2.2

        # 10. Exact method-of-images ground effect
        p = run(["ground-effect", "naca2412", "--alpha", "6", "--height", "0.25", "--inviscid"], 0)
        ge = json.loads(p.stdout)
        assert ge["ok"] is True and ge["result"]["ground_streamfunction_residual"] < 1e-12
        assert ge["result"]["cl_ratio"] > 1.05

        # 11. Kulfan CST fit, Levenberg-Marquardt DLS inverse-Cp, and cruise L/D optimizer
        p = run(["cst-fit", "naca2412", "--order", "6"], 0)
        cf = json.loads(p.stdout)
        assert cf["ok"] is True and cf["fit"]["rms_error"] < 5e-4

        p = run(["inverse-cp", "naca0012", "naca2412", "--alpha", "3", "--inviscid", "--max-iter", "6"], 0)
        icp = json.loads(p.stdout)
        assert icp["ok"] is True and icp["inverse_cp"]["reduction_ratio"] > 20.0

        p = run(["optimize", "naca0012", "--alpha", "3", "--re", "1500000", "--min-thickness", "0.10", "--max-iter", "6", "--audit-gate"], 0)
        op = json.loads(p.stdout)
        assert op["ok"] is True and op["optimization"]["audit_passed"] is True
        assert op["optimization"]["final_ld"] > op["optimization"]["initial_ld"] * 1.08

        # 12. Glauert thin-airfoil theory and Prandtl 3D finite-wing lifting-line
        p = run(["thin", "naca2412", "--alpha", "4"], 0)
        th = json.loads(p.stdout)
        assert th["ok"] is True and -2.3 < th["result"]["alpha_zero_lift_deg"] < -1.9

        p = run(["wing3d", "naca2412", "--planform", "elliptic", "--span", "10", "--root-chord", "1.5", "--alpha", "5", "--inviscid"], 0)
        we = json.loads(p.stdout)
        assert we["ok"] is True and abs(we["result"]["oswald_efficiency"] - 1.0) < 1e-11

        p = run(["wing3d", "naca2412", "--planform", "tapered", "--span", "8", "--root-chord", "1.4", "--tip-chord", "0.6", "--twist-deg", "-2", "--alpha", "5", "--re", "2500000"], 0)
        wt = json.loads(p.stdout)
        assert wt["ok"] is True and wt["result"]["cd_profile"] > 0.004 and wt["result"]["cd_induced"] > 0.004

        # 13. OAT sensitivity + SplitMix64 Monte Carlo manufacturing tolerance
        p = run(["tolerance", "naca2412", "--alpha", "4", "--re", "2000000", "--trials", "12", "--seed", "777", "--min-ld", "60"], 0)
        tol = json.loads(p.stdout)
        assert tol["ok"] is True and tol["monte_carlo"]["trials_converged"] == 12
        assert tol["sensitivity"]["roughness_cd_penalty_pct"] > 15.0

        # 14. SVG plots (Cp, Polar, Multi-element, 3D Wing) and standalone HTML report
        p = run(["svg-cp", "naca2412", "--alpha", "4", "--re", "1000000"], 0)
        assert p.stdout.startswith(b"<svg ") and b"</svg>" in p.stdout

        p = run(["svg-polar", "naca2412", "--alpha-start", "0", "--alpha-end", "6", "--alpha-step", "2"], 0)
        assert p.stdout.startswith(b"<svg ") and b"</svg>" in p.stdout

        p = run(["svg-multi", "slotted_flap", "--alpha", "4", "--inviscid"], 0)
        assert p.stdout.startswith(b"<svg ") and b"</svg>" in p.stdout

        p = run(["svg-wing", "naca2412", "--planform", "tapered", "--alpha", "5", "--inviscid"], 0)
        assert p.stdout.startswith(b"<svg ") and b"</svg>" in p.stdout

        p = run(["report", "naca2412", "--alpha", "4", "--alpha-start", "0", "--alpha-end", "6", "--alpha-step", "2", "--audit-gate"], 0)
        assert p.stdout.startswith(b"<!DOCTYPE html>") and b"AUDIT PASSED (6/6)" in p.stdout and b"Wake Drag CD" in p.stdout

        # 15. Exclusive atomic --save creates new file cleanly and refuses to overwrite existing file (exit 2)
        saved_report = tmp / "report_out.html"
        p = run(["report", "naca2412", "--alpha", "4", "--alpha-start", "0", "--alpha-end", "4", "--alpha-step", "2", "--save", str(saved_report)], 0)
        assert p.stdout == b"" and saved_report.exists()
        saved_bytes = saved_report.read_bytes()
        assert saved_bytes.startswith(b"<!DOCTYPE html>")
        # Re-running --save to the same existing file must fail with exit 2 and leave original untouched
        p = run(["report", "naca0012", "--alpha", "0", "--save", str(saved_report)], 2)
        assert b"EEXIST" in p.stderr
        assert saved_report.read_bytes() == saved_bytes

        # 16. Error boundaries: invalid UTF-8, bad Mach, bad preset, missing file, unknown command, closed stdout
        bad_utf8 = tmp / "bad.dat"
        bad_utf8.write_bytes(b"\xff\xfeinvalid")
        p = run(["validate", str(bad_utf8)], 2)
        assert b"Invalid UTF-8" in p.stderr

        run(["analyze", "naca2412", "--mach", "0.95"], 2)
        run(["multi", "nonexistent_preset"], 2)
        run(["ground-effect", "naca2412", "--height", "0.08", "--alpha", "12"], 2)
        run(["analyze", str(tmp / "nonexistent.dat")], 2)
        run(["unknown-cmd"], 2)

        # Closed stdout pipe must exit 2
        proc = subprocess.Popen(CLI + ["benchmarks"], cwd=ROOT, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
        proc.stdout.close()
        proc.stdout = None
        _, stderr = proc.communicate(timeout=30)
        assert proc.returncode == 2 and b"stdout:" in stderr

        print(json.dumps({"all_passed": True, "cli_invocations": invocations + 2}, sort_keys=True))
    finally:
        shutil.rmtree(tmp, ignore_errors=True)


if __name__ == "__main__":
    main()

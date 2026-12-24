"""Independent clean-room Python + NumPy mathematical oracle and 3-backend parity verifier.

Verifies MoonBit Airfoil against five independent mathematical oracles:
1. Clean-room NumPy single-element linear-vorticity streamfunction panel solver (5 airfoils).
2. Clean-room NumPy multi-element (2-body slotted flap) coupled streamfunction panel solver.
3. Clean-room NumPy exact method-of-images ground-effect panel solver.
4. Clean-room NumPy Prandtl 3D finite-wing lifting-line Fourier solver (elliptic + tapered).
5. Exact 3-backend (JS, Wasm-GC, Native) floating-point cross-parity + release timing on public_consumer.
"""

import json
import math
import pathlib
import subprocess
import time
import numpy as np


ROOT = pathlib.Path(__file__).resolve().parents[1]


def panel_vortex_coeffs_vec(pt: np.ndarray, p1: np.ndarray, s_len: np.ndarray, tx: np.ndarray, ty: np.ndarray):
    """Vectorized analytical linear-vorticity streamfunction panel coefficients (a, b)."""
    nx, ny = -ty, tx
    rx = pt[0] - p1[:, 0]
    ry = pt[1] - p1[:, 1]
    x1 = rx * tx + ry * ty
    x2 = x1 - s_len
    z = rx * nx + ry * ny
    r1_sq = x1 * x1 + z * z
    r2_sq = x2 * x2 + z * z
    g1 = np.where(r1_sq <= 1e-24, 0.0, 0.5 * np.log(np.maximum(r1_sq, 1e-24)))
    g2 = np.where(r2_sq <= 1e-24, 0.0, 0.5 * np.log(np.maximum(r2_sq, 1e-24)))
    dtheta = np.where(np.abs(z) <= 1e-14, 0.0, np.arctan2(z * s_len, x1 * x2 + z * z))
    i0 = x1 * g1 - x2 * g2 - s_len + z * dtheta
    j1 = 0.5 * (r1_sq * g1 - r2_sq * g2) - 0.25 * (x1 * x1 - x2 * x2)
    i1 = x1 * i0 - j1
    inv_2pi = 0.5 / math.pi
    b_c = inv_2pi * (i1 / s_len)
    a_c = inv_2pi * (i0 - i1 / s_len)
    return a_c, b_c


def numpy_linear_vorticity_solve(points: np.ndarray, alpha_deg: float) -> tuple[float, float, np.ndarray]:
    """Independent NumPy single-element sharp-TE linear-vorticity panel solver."""
    m = len(points)
    dx = points[1:, 0] - points[:-1, 0]
    dy = points[1:, 1] - points[:-1, 1]
    s_len = np.hypot(dx, dy)
    tx, ty = dx / s_len, dy / s_len

    dim = m + 1
    A = np.zeros((dim, dim), dtype=np.float64)
    for i in range(m - 1):
        a_c, b_c = panel_vortex_coeffs_vec(points[i], points[:-1], s_len, tx, ty)
        A[i, : m - 1] += a_c
        A[i, 1:m] += b_c
        A[i, m] = -1.0

    A[m - 1, [0, 1, 2, m - 3, m - 2, m - 1]] = [1.0, -2.0, 1.0, -1.0, 2.0, -1.0]
    A[m, [0, m - 1]] = [1.0, 1.0]

    alpha = math.radians(alpha_deg)
    ca, sa = math.cos(alpha), math.sin(alpha)
    rhs = np.zeros(dim, dtype=np.float64)
    rhs[: m - 1] = -(points[: m - 1, 1] * ca - points[: m - 1, 0] * sa)

    sol = np.linalg.solve(A, rhs)
    gamma = sol[:m]
    cp = 1.0 - gamma * gamma

    xm = 0.5 * (points[:-1, 0] + points[1:, 0])
    ym = 0.5 * (points[:-1, 1] + points[1:, 1])
    cpm = 0.5 * (cp[:-1] + cp[1:])
    fx = -np.sum(cpm * dy)
    fy = np.sum(cpm * dx)
    cm_q = -np.sum(cpm * ((xm - 0.25) * dx + ym * dy))
    te_mid = 0.5 * (points[0] + points[-1])
    chord = float(np.max(np.hypot(points[:, 0] - te_mid[0], points[:, 1] - te_mid[1])))
    cl = (fy * ca - fx * sa) / chord
    cm_q = cm_q / (chord * chord)
    return float(cl), float(cm_q), cp


def numpy_multi_element_solve(elem_points: list[np.ndarray], alpha_deg: float, ref_chord: float = 1.0, ref_x_mom: float = 0.25):
    """Independent NumPy coupled K-body linear-vorticity streamfunction solver."""
    offsets = []
    off = 0
    geoms = []
    for pts in elem_points:
        m = len(pts)
        dx = pts[1:, 0] - pts[:-1, 0]
        dy = pts[1:, 1] - pts[:-1, 1]
        s_len = np.hypot(dx, dy)
        geoms.append((pts, m, dx, dy, s_len, dx / s_len, dy / s_len, off))
        offsets.append(off)
        off += m + 1
    dim = off
    A = np.zeros((dim, dim), dtype=np.float64)
    rhs = np.zeros(dim, dtype=np.float64)
    alpha = math.radians(alpha_deg)
    ca, sa = math.cos(alpha), math.sin(alpha)

    for pts_a, ma, _, _, _, _, _, off_a in geoms:
        for i in range(ma - 1):
            row = off_a + i
            for pts_b, mb, _, _, s_b, tx_b, ty_b, off_b in geoms:
                a_c, b_c = panel_vortex_coeffs_vec(pts_a[i], pts_b[:-1], s_b, tx_b, ty_b)
                A[row, off_b : off_b + mb - 1] += a_c
                A[row, off_b + 1 : off_b + mb] += b_c
            A[row, off_a + ma] = -1.0
            rhs[row] = -(pts_a[i, 1] * ca - pts_a[i, 0] * sa)
        A[off_a + ma - 1, [off_a, off_a + 1, off_a + 2, off_a + ma - 3, off_a + ma - 2, off_a + ma - 1]] = [1, -2, 1, -1, 2, -1]
        A[off_a + ma, [off_a, off_a + ma - 1]] = [1.0, 1.0]

    sol = np.linalg.solve(A, rhs)
    cls = []
    cl_tot = 0.0
    cm_tot = 0.0
    for pts, m, dx, dy, _, _, _, off_k in geoms:
        g = sol[off_k : off_k + m]
        cp = 1.0 - g * g
        xm = 0.5 * (pts[:-1, 0] + pts[1:, 0])
        ym = 0.5 * (pts[:-1, 1] + pts[1:, 1])
        cpm = 0.5 * (cp[:-1] + cp[1:])
        fx = -np.sum(cpm * dy)
        fy = np.sum(cpm * dx)
        cl_k = (-fx * sa + fy * ca) / ref_chord
        cm_k = -np.sum(cpm * ((xm - ref_x_mom) * dx + ym * dy)) / (ref_chord * ref_chord)
        cls.append(float(cl_k))
        cl_tot += cl_k
        cm_tot += cm_k
    return float(cl_tot), float(cm_tot), cls


def numpy_ground_effect_solve(points: np.ndarray, alpha_deg: float, height_over_chord: float) -> tuple[float, float]:
    """Independent NumPy exact method-of-images ground-effect solver."""
    alpha = math.radians(alpha_deg)
    ca, sa = math.cos(alpha), math.sin(alpha)
    ground_y = -height_over_chord
    rx0 = points[:, 0] - 0.25
    ry0 = points[:, 1]
    pts = np.column_stack([0.25 + rx0 * ca + ry0 * sa, -rx0 * sa + ry0 * ca])
    img = np.column_stack([pts[:, 0], 2.0 * ground_y - pts[:, 1]])

    m = len(pts)
    dx = pts[1:, 0] - pts[:-1, 0]
    dy = pts[1:, 1] - pts[:-1, 1]
    s_len = np.hypot(dx, dy)
    tx, ty = dx / s_len, dy / s_len

    dim = m + 1
    A = np.zeros((dim, dim), dtype=np.float64)
    rhs = np.zeros(dim, dtype=np.float64)
    for i in range(m - 1):
        ar, br = panel_vortex_coeffs_vec(pts[i], pts[:-1], s_len, tx, ty)
        ai, bi = panel_vortex_coeffs_vec(pts[i], img[:-1], s_len, tx, -ty)
        A[i, : m - 1] += ar - ai
        A[i, 1:m] += br - bi
        A[i, m] = -1.0
        rhs[i] = -pts[i, 1]
    A[m - 1, [0, 1, 2, m - 3, m - 2, m - 1]] = [1.0, -2.0, 1.0, -1.0, 2.0, -1.0]
    A[m, [0, m - 1]] = [1.0, 1.0]

    sol = np.linalg.solve(A, rhs)
    gamma = sol[:m]
    cp = 1.0 - gamma * gamma
    xm = 0.5 * (pts[:-1, 0] + pts[1:, 0])
    ym = 0.5 * (pts[:-1, 1] + pts[1:, 1])
    cpm = 0.5 * (cp[:-1] + cp[1:])
    fy = np.sum(cpm * dx)
    cm_q = -np.sum(cpm * ((xm - 0.25) * dx + ym * dy))
    te_mid = 0.5 * (pts[0] + pts[-1])
    chord = float(np.max(np.hypot(pts[:, 0] - te_mid[0], pts[:, 1] - te_mid[1])))
    return float(fy / chord), float(cm_q / (chord * chord))


def numpy_lifting_line_solve(span: float, c_r: float, c_t: float, twist_deg: float, a0: float, alpha_l0_deg: float, alpha_deg: float, n_terms: int = 25):
    """Independent NumPy Prandtl monoplane lifting-line solver for tapered wings."""
    thetas = np.array([(k + 1) * 0.5 * math.pi / n_terms for k in range(n_terms)], dtype=np.float64)
    odds = np.array([2 * m + 1 for m in range(n_terms)], dtype=np.float64)
    eta = np.cos(thetas)
    chords = c_r + (c_t - c_r) * eta
    mu = a0 * chords / (4.0 * span)
    sin_th = np.sin(thetas)
    M = (sin_th[:, None] + odds[None, :] * mu[:, None]) * np.sin(thetas[:, None] * odds[None, :])
    rhs = mu * sin_th * np.radians(alpha_deg + twist_deg * eta - alpha_l0_deg)
    A = np.linalg.solve(M, rhs)
    area = 0.5 * span * (c_r + c_t)
    ar = span * span / area
    cl_3d = math.pi * ar * A[0]
    cdi = math.pi * ar * float(np.sum(odds * A * A))
    oswald = float((A[0] * A[0]) / np.sum(odds * A * A))
    return float(cl_3d), float(cdi), float(oswald)


def run_cli_json(args: list[str]) -> dict:
    p = subprocess.run(
        ["node", str(ROOT / "tools" / "airfoil.cjs")] + args,
        cwd=ROOT,
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        check=True,
        timeout=60,
    )
    return json.loads(p.stdout)


def verify_panel_vs_numpy() -> dict:
    cases = [
        ("naca0012", 5.0),
        ("naca2412", 4.0),
        ("naca4412", 3.0),
        ("joukowsky_sym", 5.0),
        ("joukowsky_cam", 4.0),
    ]
    max_cl_err = 0.0
    max_cm_err = 0.0
    max_cp_err = 0.0
    for name, alpha in cases:
        payload = run_cli_json(["analyze", name, "--alpha", str(alpha), "--inviscid", "--panels", "140"])
        assert payload["ok"] and payload["audit"]["all_passed"], name
        nodes = payload["result"]["nodes"]
        pts = np.array([[nd["x"], nd["y"]] for nd in nodes], dtype=np.float64)
        mb_cp = np.array([nd["cp"] for nd in nodes], dtype=np.float64)
        np_cl, np_cm, np_cp = numpy_linear_vorticity_solve(pts, alpha)
        cl_err = abs(payload["result"]["cl"] - np_cl)
        cm_err = abs(payload["result"]["cm_quarter_chord"] - np_cm)
        cp_err = float(np.max(np.abs(mb_cp - np_cp)))
        max_cl_err = max(max_cl_err, cl_err)
        max_cm_err = max(max_cm_err, cm_err)
        max_cp_err = max(max_cp_err, cp_err)
        assert cl_err < 1e-11, (name, cl_err)
        assert cm_err < 1e-11, (name, cm_err)
        assert cp_err < 1e-9, (name, cp_err)
    return {
        "cases": len(cases),
        "max_cl_err": max_cl_err,
        "max_cm_err": max_cm_err,
        "max_cp_err": max_cp_err,
    }


def verify_multi_element_vs_numpy() -> dict:
    payload = run_cli_json(["multi", "slotted_flap", "--alpha", "4", "--flap-deg", "22", "--inviscid"])
    assert payload["ok"]
    res = payload["result"]
    elem_pts = [
        np.array([[nd["x"], nd["y"]] for nd in e["nodes"]], dtype=np.float64)
        for e in res["elements"]
    ]
    np_cl, np_cm, np_cls = numpy_multi_element_solve(elem_pts, 4.0)
    cl_err = abs(res["cl_total"] - np_cl)
    cm_err = abs(res["cm_total"] - np_cm)
    elem_err = max(abs(res["elements"][i]["cl"] - np_cls[i]) for i in range(len(np_cls)))
    assert cl_err < 1e-11, cl_err
    assert cm_err < 1e-11, cm_err
    assert elem_err < 1e-11, elem_err
    return {"cl_total": res["cl_total"], "cl_err": cl_err, "cm_err": cm_err, "max_elem_cl_err": elem_err}


def verify_ground_effect_vs_numpy() -> dict:
    payload = run_cli_json(["ground-effect", "naca2412", "--alpha", "6", "--height", "0.25", "--inviscid", "--panels", "100"])
    assert payload["ok"]
    res = payload["result"]
    pts = np.array([[nd["x"], nd["y"]] for nd in res["nodes"]], dtype=np.float64)
    np_cl, np_cm = numpy_ground_effect_solve(pts, 6.0, 0.25)
    cl_err = abs(res["cl"] - np_cl)
    cm_err = abs(res["cm_c4"] - np_cm)
    assert cl_err < 1e-11, cl_err
    assert cm_err < 1e-11, cm_err
    assert res["ground_streamfunction_residual"] < 1e-12
    return {
        "cl": res["cl"],
        "cl_ratio": res["cl_ratio"],
        "cl_err": cl_err,
        "cm_err": cm_err,
        "ground_psi_residual": res["ground_streamfunction_residual"],
    }


def verify_wing3d_vs_numpy() -> dict:
    payload = run_cli_json([
        "wing3d", "naca2412", "--planform", "tapered",
        "--span", "8", "--root-chord", "1.4", "--tip-chord", "0.6",
        "--twist-deg", "-2", "--alpha", "5", "--terms", "25", "--inviscid",
    ])
    assert payload["ok"]
    res = payload["result"]
    np_cl, np_cdi, np_e = numpy_lifting_line_solve(
        8.0, 1.4, 0.6, -2.0,
        res["section_cl_alpha_per_rad"],
        res["section_alpha_zero_lift_deg"],
        5.0,
        25,
    )
    cl_err = abs(res["cl_3d"] - np_cl)
    cdi_err = abs(res["cd_induced"] - np_cdi)
    e_err = abs(res["oswald_efficiency"] - np_e)
    assert cl_err < 1e-12, cl_err
    assert cdi_err < 1e-12, cdi_err
    assert e_err < 1e-12, e_err
    return {"cl_3d": res["cl_3d"], "oswald_e": res["oswald_efficiency"], "cl_err": cl_err, "cdi_err": cdi_err, "oswald_err": e_err}


def verify_three_backends() -> dict:
    js_art = ROOT / "_build/js/release/build/examples/public_consumer/public_consumer.js"
    wasm_art = ROOT / "_build/wasm-gc/release/build/examples/public_consumer/public_consumer.wasm"
    native_exe = ROOT / "_build/native/release/build/examples/public_consumer/public_consumer.exe"
    if not native_exe.exists():
        native_exe = ROOT / "_build/native/release/build/examples/public_consumer/public_consumer"

    def run_cmd(cmd: list[str]) -> tuple[dict, float]:
        t0 = time.perf_counter()
        p = subprocess.run(cmd, cwd=ROOT, stdout=subprocess.PIPE, stderr=subprocess.PIPE, check=True, timeout=60)
        elapsed_ms = (time.perf_counter() - t0) * 1000.0
        return json.loads(p.stdout), elapsed_ms

    out_js, ms_js = run_cmd(["node", str(js_art)])
    out_wasm, ms_wasm = run_cmd(["moonrun", str(wasm_art)])
    out_native, ms_native = run_cmd([str(native_exe)])

    assert out_js["all_audits_passed"] is True
    assert out_wasm["all_audits_passed"] is True
    assert out_native["all_audits_passed"] is True

    max_diff = 0.0
    max_rel_diff = 0.0
    for key, val in out_js.items():
        if isinstance(val, (int, float)) and not isinstance(val, bool):
            d1 = abs(val - out_wasm[key])
            d2 = abs(val - out_native[key])
            d = max(d1, d2)
            rel = d / max(1.0, abs(val))
            max_diff = max(max_diff, d)
            max_rel_diff = max(max_rel_diff, rel)
            if key == "inverse_cp_reduction":
                assert rel < 1e-9, (key, val, out_wasm[key], out_native[key])
            else:
                assert d < 1e-11, (key, val, out_wasm[key], out_native[key])
        else:
            assert val == out_wasm[key] == out_native[key], key
    return {
        "backends": ["js", "wasm-gc", "native"],
        "fields_verified": len(out_js),
        "max_cross_backend_diff": max_diff,
        "max_cross_backend_rel_diff": max_rel_diff,
        "timings_ms": {"js": round(ms_js, 1), "wasm_gc": round(ms_wasm, 1), "native": round(ms_native, 1)},
        "joukowsky_sym_rel_err": abs(out_js["joukowsky_sym_cl"] - out_js["joukowsky_sym_exact_cl"]) / out_js["joukowsky_sym_exact_cl"],
        "joukowsky_cam_rel_err": abs(out_js["joukowsky_cam_cl"] - out_js["joukowsky_cam_exact_cl"]) / out_js["joukowsky_cam_exact_cl"],
    }


def main() -> None:
    summary = {
        "all_passed": True,
        "numpy_single_element_oracle": verify_panel_vs_numpy(),
        "numpy_multi_element_oracle": verify_multi_element_vs_numpy(),
        "numpy_ground_effect_oracle": verify_ground_effect_vs_numpy(),
        "numpy_wing3d_lifting_line_oracle": verify_wing3d_vs_numpy(),
        "three_backend_parity": verify_three_backends(),
    }
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()

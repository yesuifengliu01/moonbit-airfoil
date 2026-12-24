///|
test "panel solver matches exact analytical Joukowsky conformal oracle (symmetric & cambered)" {
  // 1. Symmetric thick Joukowsky airfoil at alpha = 0 deg and 5 deg
  let j_sym = @airfoil.Airfoil::joukowsky(-0.08, 0.0, n_panels=140)
  let solver_sym = @airfoil.PanelSolver::build(j_sym)
  let r0 = solver_sym.solve_inviscid(@airfoil.FlowConditions::inviscid(0.0))
  assert_true(r0.cl.abs() < 1.0e-10)
  assert_true(r0.cm_quarter_chord.abs() < 1.0e-4)
  assert_true(r0.streamfunction_residual < 1.0e-11)
  assert_true(r0.kutta_residual < 1.0e-12)
  assert_true(r0.cd_inviscid_residual.abs() < 5.0e-3)

  let exact5 = @airfoil.joukowsky_exact(-0.08, 0.0, 5.0, n_panels=140)
  let r5 = solver_sym.solve_inviscid(@airfoil.FlowConditions::inviscid(5.0))
  // Lift agrees with exact conformal mapping within 0.8% and circulation matches pressure Cl
  assert_true((r5.cl - exact5.cl).abs() / exact5.cl < 0.008)
  assert_true((r5.cl - r5.cl_circulation).abs() < 0.01)
  assert_true((r5.cm_quarter_chord - exact5.cm_quarter_chord).abs() < 0.005)
  // Check surface Cp agreement with exact conformal mapping (RMS over whole airfoil & max for x > 0.01)
  let mut sum_sq = 0.0
  let mut max_mid_err = 0.0
  for i in 1..<140 {
    let err = (r5.nodes[i].cp - exact5.cp[i]).abs()
    sum_sq += err * err
    if r5.nodes[i].x > 0.01 && err > max_mid_err {
      max_mid_err = err
    }
  }
  let rms_cp = (sum_sq / 139.0).sqrt()
  assert_true(rms_cp < 0.01, msg="rms_cp=\{rms_cp}")
  assert_true(max_mid_err < 0.015, msg="max_mid_err=\{max_mid_err}")

  // Verify grid convergence from 60 -> 140 panels on Joukowsky Cl
  let j_coarse = @airfoil.Airfoil::joukowsky(-0.08, 0.0, n_panels=60)
  let r_coarse = @airfoil.analyze_inviscid(j_coarse, 5.0)
  let err_coarse = (r_coarse.cl - exact5.cl).abs()
  let err_fine = (r5.cl - exact5.cl).abs()
  assert_true(err_fine < err_coarse * 0.35)

  // 2. Cambered Joukowsky airfoil at alpha = 4 deg
  let j_cam = @airfoil.Airfoil::joukowsky(-0.08, 0.06, n_panels=140)
  let exact_cam = @airfoil.joukowsky_exact(-0.08, 0.06, 4.0, n_panels=140)
  let r_cam = @airfoil.analyze_inviscid(j_cam, 4.0)
  assert_true((r_cam.cl - exact_cam.cl).abs() / exact_cam.cl < 0.01)
  assert_true(
    (r_cam.cm_quarter_chord - exact_cam.cm_quarter_chord).abs() < 0.008,
  )
}

///|
test "NACA 0012 and NACA 2412 inviscid lift slope, zero-lift angle, blunt TE, and compressibility" {
  // NACA 0012 closed TE: Cl(0) = 0, Cl(5 deg) ~ 0.60, dCl/dalpha ~ 6.85/rad (> 2*pi due to 12% thickness)
  let n0012 = @airfoil.Airfoil::naca4("0012", n_panels=140, closed_te=true)
  let s0012 = @airfoil.PanelSolver::build(n0012)
  let a0 = s0012.solve_inviscid(@airfoil.FlowConditions::inviscid(0.0))
  let a5 = s0012.solve_inviscid(@airfoil.FlowConditions::inviscid(5.0))
  assert_true(a0.cl.abs() < 1.0e-10)
  assert_true(a5.cl > 0.58 && a5.cl < 0.62)
  // Critical Mach number of NACA 0012 at alpha = 0 deg is famously ~ 0.72-0.75
  match a0.critical_mach {
    Some(mcr) => assert_true(mcr > 0.70 && mcr < 0.78)
    None => fail("expected critical Mach for NACA 0012")
  }

  // NACA 0012 open (blunt) TE also converges cleanly and agrees closely with closed TE
  let n0012_open = @airfoil.Airfoil::naca4(
    "0012",
    n_panels=140,
    closed_te=false,
  )
  let a5_open = @airfoil.analyze_inviscid(n0012_open, 5.0)
  assert_true((a5_open.cl - a5.cl).abs() < 0.015)
  assert_true(a5_open.streamfunction_residual < 1.0e-11)

  // NACA 2412: positive Cl at alpha = 0 (~0.25), nose-down Cm_c/4 (~ -0.055)
  let n2412 = @airfoil.Airfoil::naca4("2412", n_panels=140)
  let r2412 = @airfoil.analyze_inviscid(n2412, 0.0)
  assert_true(r2412.cl > 0.22 && r2412.cl < 0.28)
  assert_true(
    r2412.cm_quarter_chord < -0.045 && r2412.cm_quarter_chord > -0.068,
  )

  // Karman-Tsien & Prandtl-Glauert amplify suction peak and lift at M = 0.5
  let r_pg = @airfoil.analyze_inviscid(
    n2412,
    4.0,
    mach=0.5,
    compressibility=PrandtlGlauert,
  )
  let r_kt = @airfoil.analyze_inviscid(
    n2412,
    4.0,
    mach=0.5,
    compressibility=KarmanTsien,
  )
  let r_inc = @airfoil.analyze_inviscid(n2412, 4.0)
  // PG ratio is exactly 1 / sqrt(1 - 0.25) = 1.1547
  assert_true((r_pg.cl / r_inc.cl - 1.0 / 0.75.sqrt()).abs() < 1.0e-10)
  assert_true(r_kt.cl > r_pg.cl)
}

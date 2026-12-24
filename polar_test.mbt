///|
test "NACA 2412 viscous polar extracts alpha_L0, Cl_alpha, x_ac, L/D_max, and XFOIL .pol export" {
  let n2412 = @airfoil.Airfoil::naca4("2412", n_panels=100)
  let base = @airfoil.FlowConditions::viscous(0.0, 1.0e6)
  let polar = @airfoil.run_polar_sweep(n2412, base, -4.0, 10.0, 2.0)
  assert_eq(polar.points.length(), 8)
  // Zero-lift angle of NACA 2412 is ~ -2.1 deg
  match polar.alpha_zero_lift_deg {
    Some(azl) => assert_true(azl < -1.5 && azl > -2.8, msg="azl=\{azl}")
    None => fail("expected alpha_zero_lift_deg")
  }
  // Lift-curve slope near 2*pi (~ 5.2 .. 6.8 / rad)
  match polar.cl_alpha_per_rad {
    Some(cla) => assert_true(cla > 5.0 && cla < 7.2, msg="cla=\{cla}")
    None => fail("expected cl_alpha_per_rad")
  }
  // Aerodynamic center near quarter-chord (0.20 .. 0.30)
  match polar.aerodynamic_center_x {
    Some(xac) => assert_true(xac > 0.20 && xac < 0.30, msg="xac=\{xac}")
    None => fail("expected aerodynamic_center_x")
  }
  match polar.ld_max {
    Some(ld) => assert_true(ld > 45.0, msg="ld_max=\{ld}")
    None => fail("expected ld_max")
  }
  let pol_text = polar.to_xfoil_polar()
  assert_true(pol_text.contains("NACA 2412"))
  assert_true(pol_text.contains("Top_Xtr"))
}

///|
test "solve_for_cl hits target Cl and compare_polars detects flap lift shift" {
  let n2412 = @airfoil.Airfoil::naca4("2412", n_panels=100)
  let base = @airfoil.FlowConditions::viscous(0.0, 1.0e6)
  let res = @airfoil.solve_for_cl(n2412, base, 0.50, tol=5.0e-4)
  assert_true((res.cl - 0.50).abs() <= 5.0e-4, msg="cl=\{res.cl}")
  assert_true(res.conditions.alpha_deg > 1.5 && res.conditions.alpha_deg < 4.5)

  // Deflecting a 10-deg flap markedly increases lift -> compare_polars flags regression vs clean wing
  let flapped = n2412.deflect_flap(0.75, 10.0)
  let p_clean = @airfoil.run_polar_sweep(
    n2412,
    @airfoil.FlowConditions::inviscid(0.0),
    0.0,
    4.0,
    2.0,
  )
  let p_flap = @airfoil.run_polar_sweep(
    flapped,
    @airfoil.FlowConditions::inviscid(0.0),
    0.0,
    4.0,
    2.0,
  )
  let diff_self = @airfoil.compare_polars(p_clean, p_clean)
  assert_true(diff_self.passed)
  assert_true(diff_self.max_abs_delta_cl < 1.0e-12)

  let diff_flap = @airfoil.compare_polars(p_clean, p_flap, tol_cl=0.05)
  assert_true(!diff_flap.passed)
  // Flap increased Cl substantially (> +0.4)
  assert_true(diff_flap.rows[0].delta_cl > 0.4)
}

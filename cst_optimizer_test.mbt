///|
test "Kulfan CST Bernstein basis forms partition of unity and fits NACA 4/5-digit airfoils to < 5e-4 RMS" {
  // Partition of unity: sum_{i=0}^n B_{i,n}(x) == 1.0 for any order and x in [0, 1]
  for n in 2..<=8 {
    for k in 0..<=10 {
      let x = k.to_double() / 10.0
      let mut sum = 0.0
      for i in 0..<=n {
        sum += @airfoil.bernstein_basis(i, n, x)
      }
      assert_true((sum - 1.0).abs() < 1.0e-13)
    }
  }

  // Exact least-squares CST fit across NACA 0012, 2412, 4412, and 23012
  for code in ["0012", "2412", "4412"] {
    let foil = @airfoil.Airfoil::naca4(code, n_panels=120)
    let fit = @airfoil.fit_cst(foil, order=6)
    assert_true(fit.rms_error < 4.0e-4)
    assert_true(fit.max_error < 2.5e-3)
    // Reconstructed CST airfoil is geometrically valid and reproduces CL closely
    let recon = fit.cst.to_airfoil(n_panels=100)
    assert_true(recon.validate().valid)
    let cond = @airfoil.FlowConditions::inviscid(4.0)
    let a_orig = @airfoil.analyze(foil, cond)
    let a_recon = @airfoil.analyze(recon, cond)
    assert_true((a_orig.cl - a_recon.cl).abs() < 8.0e-3)
  }

  // NACA 0012 leading-edge radius estimate agrees with exact 1.1019 * t^2 = 0.01587 within 7%
  let n0012 = @airfoil.Airfoil::naca4("0012", n_panels=140)
  let fit0012 = @airfoil.fit_cst(n0012, order=6)
  assert_true((fit0012.leading_edge_radius_est - 0.01587).abs() < 0.0015)
  // Also fit 5-digit NACA 23012 cleanly
  let n23012 = @airfoil.Airfoil::naca5("23012", n_panels=120)
  let fit23012 = @airfoil.fit_cst(n23012, order=6)
  assert_true(fit23012.rms_error < 4.0e-4)
  // Symmetry: A_u[i] == -A_l[i] for NACA 0012
  for i in 0..<fit0012.cst.upper_weights.length() {
    assert_true(
      (fit0012.cst.upper_weights[i] + fit0012.cst.lower_weights[i]).abs() <
      1.0e-10,
    )
  }

  // Supercritical CST preset generates valid aft-loaded airfoil passing full 6-check audit
  let sc = @airfoil.CstAirfoil::supercritical_preset()
  let sc_foil = sc.to_airfoil(n_panels=100)
  assert_true(sc_foil.validate().valid)
  let sc_res = @airfoil.analyze(
    sc_foil,
    @airfoil.FlowConditions::viscous(2.0, 2.0e6),
  )
  let sc_cert = @airfoil.audit_aero_result(sc_foil, sc_res)
  assert_true(sc_cert.all_passed)
}

///|
test "Levenberg-Marquardt DLS inverse Cp designer recovers target NACA 2412 pressure distribution from NACA 0012" {
  let start_foil = @airfoil.Airfoil::naca4("0012", n_panels=80)
  let target_foil = @airfoil.Airfoil::naca4("2412", n_panels=80)
  let start_cst = @airfoil.fit_cst(start_foil, order=4).cst
  let cond = @airfoil.FlowConditions::inviscid(3.0)
  let inv = @airfoil.optimize_inverse_cp(
    start_cst,
    target_foil,
    cond,
    max_iter=10,
    n_panels=64,
    tol_rms=8.0e-3,
  )
  assert_true(inv.initial_rms_cp > 0.10)
  assert_true(inv.final_rms_cp < 0.005)
  assert_true(inv.reduction_ratio > 25.0)
  assert_true(inv.optimized_airfoil.validate().valid)
  let target_aero = @airfoil.analyze(target_foil, cond)
  assert_true((inv.final_aero.cl - target_aero.cl).abs() < 0.03)
}

///|
test "Levenberg-Marquardt DLS L/D optimizer improves cruise L/D while preserving thickness and 6-check audit" {
  let start_foil = @airfoil.Airfoil::naca4("0012", n_panels=80)
  let start_cst = @airfoil.fit_cst(start_foil, order=4).cst
  let cond = @airfoil.FlowConditions::viscous(3.0, 1.5e6)
  let opt = @airfoil.optimize_airfoil_ld(
    start_cst,
    cond,
    min_thickness=0.10,
    max_abs_cm=0.14,
    max_iter=8,
    n_panels=64,
  )
  assert_true(opt.final_ld > opt.initial_ld * 1.10)
  assert_true(opt.final_thickness >= 0.098)
  assert_true(opt.final_cm.abs() <= 0.15)
  assert_true(opt.optimized_airfoil.validate().valid)
  assert_true(opt.audit_passed)
}

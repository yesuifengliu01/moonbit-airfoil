///|
test "all 15 built-in benchmark airfoils pass 6-check physics audit in inviscid and viscous modes" {
  let names = @airfoil.benchmark_names()
  assert_eq(names.length(), 15)
  for name in names {
    let foil = @airfoil.benchmark_airfoil(name, n_panels=120)
    let solver = @airfoil.PanelSolver::build(foil)
    // Inviscid audit at alpha = 3 deg
    let r_inv = solver.solve(@airfoil.FlowConditions::inviscid(3.0))
    let cert_inv = @airfoil.audit_aero_result(foil, r_inv)
    assert_eq(cert_inv.checks.length(), 6)
    assert_true(
      cert_inv.all_passed,
      msg="inviscid audit failed for \{name}: \{@debug.Debug::to_repr(cert_inv)}",
    )
    // Viscous coupled audit at alpha = 3 deg, Re = 1.5e6
    let r_visc = solver.solve(@airfoil.FlowConditions::viscous(3.0, 1.5e6))
    let cert_visc = @airfoil.audit_aero_result(foil, r_visc)
    assert_eq(cert_visc.checks.length(), 6)
    assert_true(
      cert_visc.all_passed,
      msg="viscous audit failed for \{name}: \{@debug.Debug::to_repr(cert_visc)}",
    )
  }
}

///|
test "benchmark_airfoil dynamically generates arbitrary NACA 4/5-digit codes" {
  let f4 = @airfoil.benchmark_airfoil("NACA6415", n_panels=100)
  assert_eq(f4.name, "NACA 6415")
  assert_true(f4.validate().valid)
  let f5 = @airfoil.benchmark_airfoil("naca23015", n_panels=100)
  assert_eq(f5.name, "NACA 23015")
  assert_true(f5.validate().valid)
}

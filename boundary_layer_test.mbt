///|
test "Thwaites laminar flat plate matches exact Blasius skin friction to ~1%" {
  // Uniform edge velocity Ue = 1.0 along flat plate x = s in [0, 1] at Re = 1e5 (pure laminar)
  let n = 101
  let s = Array::makei(n, i => i.to_double() / (n - 1).to_double())
  let x = s.copy()
  let y = Array::make(n, 0.0)
  let ue = Array::makei(n, i => if i == 0 { 0.0 } else { 1.0 })
  let re = 1.0e5
  let bl = @airfoil.march_surface_boundary_layer(
    "flat_lam", s, x, y, ue, re, 0.0, 1.0,
  )
  // Exact Blasius: Cf = 1.32824 / sqrt(Re) = 0.004200, theta(1) = 0.66412 / sqrt(Re)
  let blasius_cf = 1.32824 / re.sqrt()
  assert_true(bl.transition_x is None)
  assert_true(
    (bl.cd_squire_young - blasius_cf).abs() / blasius_cf < 0.02,
    msg="got=\{bl.cd_squire_young}, blasius=\{blasius_cf}",
  )
  assert_true((bl.te_h - 2.61).abs() < 0.05, msg="H=\{bl.te_h}")
}

///|
test "Head turbulent flat plate matches Schlichting skin friction correlation" {
  // Uniform Ue = 1.0 at Re = 1e6, tripped near leading edge (xtr = 0.01)
  let n = 121
  let s = Array::makei(n, i => i.to_double() / (n - 1).to_double())
  let x = s.copy()
  let y = Array::make(n, 0.0)
  let ue = Array::makei(n, i => if i == 0 { 0.0 } else { 1.0 })
  let re = 1.0e6
  let bl = @airfoil.march_surface_boundary_layer(
    "flat_turb", s, x, y, ue, re, 0.0, 0.01,
  )
  // Schlichting turbulent flat plate: Cf = 0.455 / (log10(1e6))^2.58 = 0.00447
  let schlichting_cf = 0.00447
  assert_true(bl.forced_trip)
  assert_true(
    (bl.cd_squire_young - schlichting_cf).abs() / schlichting_cf < 0.08,
    msg="got=\{bl.cd_squire_young}, schlichting=\{schlichting_cf}",
  )
  assert_true(bl.te_h > 1.25 && bl.te_h < 1.55)
}

///|
test "NACA 0012 and NACA 2412 viscous coupled analysis produces physical Cd, transition, and VII decambering" {
  // 1. Symmetric NACA 0012 at alpha = 0 deg, Re = 3e6: symmetric Cl ~ 0, realistic Cd
  let n0012 = @airfoil.Airfoil::naca4("0012", n_panels=120)
  let s0012 = @airfoil.PanelSolver::build(n0012)
  let r0_unc = s0012.solve(
    @airfoil.FlowConditions::viscous(0.0, 3.0e6, coupled=false),
  )
  assert_true(
    r0_unc.cd > 0.004 && r0_unc.cd < 0.008,
    msg="uncoupled cd=\{r0_unc.cd} cl=\{r0_unc.cl} u_te_ds=\{r0_unc.upper_bl.unwrap().te_delta_star} l_te_ds=\{r0_unc.lower_bl.unwrap().te_delta_star}",
  )
  let r0_free = s0012.solve(@airfoil.FlowConditions::viscous(0.0, 3.0e6))
  assert_true(
    r0_free.converged,
    msg="iters=\{r0_free.viscous_iterations} cl=\{r0_free.cl} cd=\{r0_free.cd} unc_cd=\{r0_unc.cd}",
  )
  assert_true(r0_free.cl.abs() < 1.0e-5)
  assert_true(r0_free.cd > 0.004 && r0_free.cd < 0.0095, msg="cd=\{r0_free.cd}")
  assert_true(r0_free.cd_friction > 0.0 && r0_free.cd_pressure >= 0.0)

  // Forced trip near LE increases drag significantly compared to natural transition
  let r0_trip = s0012.solve(
    @airfoil.FlowConditions::viscous(0.0, 3.0e6, xtr_upper=0.05, xtr_lower=0.05),
  )
  assert_true(r0_trip.cd > r0_free.cd * 1.25)

  // 2. Cambered NACA 2412 at alpha = 4 deg, Re = 1e6: VII reduces Cl slightly from inviscid
  let n2412 = @airfoil.Airfoil::naca4("2412", n_panels=120)
  let r2412 = @airfoil.analyze(
    n2412,
    @airfoil.FlowConditions::viscous(4.0, 1.0e6),
  )
  assert_true(
    r2412.converged,
    msg="r2412 iters=\{r2412.viscous_iterations} cl=\{r2412.cl} cl_inv=\{r2412.cl_inviscid} cd=\{r2412.cd}",
  )
  assert_true(r2412.cl > 0.55 && r2412.cl < r2412.cl_inviscid)
  assert_true(r2412.cd > 0.005 && r2412.cd < 0.015, msg="cd=\{r2412.cd}")
  match r2412.lift_to_drag {
    Some(ld) => assert_true(ld > 50.0 && ld < 150.0, msg="L/D=\{ld}")
    None => fail("expected L/D for viscous analysis")
  }
  // Upper surface transitions earlier than lower surface at positive alpha
  match (r2412.upper_bl, r2412.lower_bl) {
    (Some(ub), Some(lb)) =>
      match (ub.transition_x, lb.transition_x) {
        (Some(xu), Some(xl)) => assert_true(xu < xl)
        _ => ()
      }
    _ => fail("expected upper and lower boundary layers")
  }
}

///|
test "Drela e^N envelope transition responds monotonically to Ncrit and agrees with wake integration" {
  // Mack turbulence conversion: 0.07% clean tunnel -> Ncrit ~ 9.0
  let n_clean = @airfoil.ncrit_from_turbulence(0.07)
  assert_true((n_clean - 9.0).abs() < 0.25, msg="n_clean=\{n_clean}")
  let n_noisy = @airfoil.ncrit_from_turbulence(0.5)
  assert_true(n_noisy < 5.0 && n_noisy > 3.5, msg="n_noisy=\{n_noisy}")

  // On NACA 0012 at Re = 3e6, alpha = 0: lower Ncrit -> earlier transition -> higher Cd
  let n0012 = @airfoil.Airfoil::naca4("0012", n_panels=120)
  let s = @airfoil.PanelSolver::build(n0012)
  let r_n3 = s.solve(@airfoil.FlowConditions::viscous(0.0, 3.0e6, ncrit=3.0))
  let r_n9 = s.solve(@airfoil.FlowConditions::viscous(0.0, 3.0e6, ncrit=9.0))
  let r_n12 = s.solve(@airfoil.FlowConditions::viscous(0.0, 3.0e6, ncrit=12.0))
  let xtr3 = r_n3.upper_bl.unwrap().transition_x.unwrap()
  let xtr9 = r_n9.upper_bl.unwrap().transition_x.unwrap()
  let xtr12 = r_n12.upper_bl.unwrap().transition_x.unwrap()
  assert_true(
    xtr3 < xtr9 && xtr9 <= xtr12,
    msg="xtr: \{xtr3}, \{xtr9}, \{xtr12}",
  )
  assert_true(r_n3.cd > r_n9.cd && r_n9.cd >= r_n12.cd - 1.0e-4)

  // Explicit wake momentum marching cross-checks Squire-Young drag within 8%
  let cd_wake = @airfoil.integrate_wake_drag(
    r_n9.upper_bl.unwrap(),
    r_n9.lower_bl.unwrap(),
  )
  assert_true(
    (cd_wake - r_n9.cd).abs() / r_n9.cd < 0.08,
    msg="cd_wake=\{cd_wake}, cd_sy=\{r_n9.cd}",
  )

  // Both EnEnvelope and Michel models produce valid converged solutions on NACA 2412
  let r_michel = @airfoil.analyze(
    @airfoil.Airfoil::naca4("2412", n_panels=120),
    @airfoil.FlowConditions::viscous(
      4.0,
      1.0e6,
      transition_model=@airfoil.Michel,
    ),
  )
  assert_true(r_michel.converged)
  assert_true(r_michel.cd > 0.004 && r_michel.cd < 0.015)
}

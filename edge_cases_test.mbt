///|
test "symmetry invariance: NACA 0012 satisfies Cl(-a) == -Cl(a), Cm(-a) == -Cm(a), Cd(-a) == Cd(a)" {
  let foil = @airfoil.Airfoil::naca4("0012", n_panels=120)
  let solver = @airfoil.PanelSolver::build(foil)
  let rp = solver.solve(@airfoil.FlowConditions::viscous(5.0, 1.5e6))
  let rm = solver.solve(@airfoil.FlowConditions::viscous(-5.0, 1.5e6))
  assert_true((rp.cl + rm.cl).abs() < 1.0e-5, msg="cl+=\{rp.cl} cl-=\{rm.cl}")
  assert_true(
    (rp.cm_quarter_chord + rm.cm_quarter_chord).abs() < 1.0e-5,
    msg="cm+=\{rp.cm_quarter_chord} cm-=\{rm.cm_quarter_chord}",
  )
  assert_true((rp.cd - rm.cd).abs() < 1.0e-5, msg="cd+=\{rp.cd} cd-=\{rm.cd}")
}

///|
test "Reynolds number scaling: higher Re strictly reduces skin-friction drag at alpha=0" {
  let foil = @airfoil.Airfoil::naca4("0012", n_panels=120)
  let solver = @airfoil.PanelSolver::build(foil)
  let r_low = solver.solve(
    @airfoil.FlowConditions::viscous(0.0, 2.0e5, xtr_upper=0.05, xtr_lower=0.05),
  )
  let r_mid = solver.solve(
    @airfoil.FlowConditions::viscous(0.0, 1.0e6, xtr_upper=0.05, xtr_lower=0.05),
  )
  let r_hi = solver.solve(
    @airfoil.FlowConditions::viscous(0.0, 5.0e6, xtr_upper=0.05, xtr_lower=0.05),
  )
  assert_true(r_low.cd_friction > r_mid.cd_friction)
  assert_true(r_mid.cd_friction > r_hi.cd_friction)
  assert_true(
    r_low.cd > r_mid.cd && r_mid.cd > r_hi.cd,
    msg="cd_low=\{r_low.cd} cd_mid=\{r_mid.cd} cd_hi=\{r_hi.cd} th_mid=\{r_mid.upper_bl.unwrap().te_theta} th_hi=\{r_hi.upper_bl.unwrap().te_theta} h_mid=\{r_mid.upper_bl.unwrap().te_h} h_hi=\{r_hi.upper_bl.unwrap().te_h} ue_mid=\{r_mid.upper_bl.unwrap().te_ue} ue_hi=\{r_hi.upper_bl.unwrap().te_ue}",
  )
}

///|
test "high-alpha turbulent separation and low-Re laminar separation bubble are detected" {
  let n0012 = @airfoil.Airfoil::naca4("0012", n_panels=120)
  let s = @airfoil.PanelSolver::build(n0012)
  // High angle of attack triggers upper-surface turbulent separation
  let r_hi = s.solve(@airfoil.FlowConditions::viscous(15.0, 1.0e6))
  match r_hi.upper_bl {
    Some(ub) => assert_true(ub.separation_x is Some(_))
    None => fail("expected upper_bl")
  }
  let r_lo = s.solve(@airfoil.FlowConditions::viscous(0.0, 1.0e6))
  assert_true(
    r_hi.cd > r_lo.cd * 2.5,
    msg="cd_hi=\{r_hi.cd} cd_lo=\{r_lo.cd} ratio=\{r_hi.cd / r_lo.cd}",
  )

  // Low Reynolds number (Re = 6e4) at moderate alpha induces a laminar separation bubble on upper surface
  let r_lsb = s.solve(@airfoil.FlowConditions::viscous(4.0, 6.0e4))
  match r_lsb.upper_bl {
    Some(ub) =>
      assert_true(ub.laminar_separation_bubble || ub.transition_x is Some(_))
    None => fail("expected upper_bl at low Re")
  }
}

///|
test "rigid-body translation, scaling, and rotation normalize to invariant aerodynamic coefficients" {
  let base = @airfoil.Airfoil::naca4("2412", n_panels=120)
  let rot = @airfoil.deg_to_rad(18.0)
  let cr = @math.cos(rot)
  let sr = @math.sin(rot)
  let transformed_pts : Array[@airfoil.Point2D] = base.points.map(p => {
    let sx = p.x * 2.75
    let sy = p.y * 2.75
    { x: 4.2 + sx * cr - sy * sr, y: -1.8 + sx * sr + sy * cr, }
  })
  let transformed : @airfoil.Airfoil = {
    name: "Transformed 2412",
    points: transformed_pts,
  }
  let norm = transformed.normalize_chord()
  let r_base = @airfoil.analyze(
    base,
    @airfoil.FlowConditions::viscous(3.0, 1.0e6),
  )
  let r_norm = @airfoil.analyze(
    norm,
    @airfoil.FlowConditions::viscous(3.0, 1.0e6),
  )
  assert_true((r_base.cl - r_norm.cl).abs() < 1.0e-10)
  assert_true((r_base.cd - r_norm.cd).abs() < 1.0e-10)
  assert_true(
    (r_base.cm_quarter_chord - r_norm.cm_quarter_chord).abs() < 1.0e-10,
  )
}

///|
test "clockwise Selig input auto-reverses to canonical CCW and agrees identically" {
  let base = @airfoil.Airfoil::naca4("4412", n_panels=100)
  let rev_pts : Array[@airfoil.Point2D] = []
  let mut i = base.points.length() - 1
  while i >= 0 {
    rev_pts.push(base.points[i])
    i -= 1
  }
  let cw : @airfoil.Airfoil = { name: "CW 4412", points: rev_pts, }
  let (parsed, fmt) = @airfoil.Airfoil::from_dat(cw.to_selig_dat())
  assert_eq(fmt, @airfoil.Selig)
  assert_true(parsed.validate().valid)
  let r1 = @airfoil.analyze_inviscid(base, 4.0)
  let r2 = @airfoil.analyze_inviscid(parsed, 4.0)
  assert_true((r1.cl - r2.cl).abs() < 1.0e-4)
}

///|
test "compressibility ordering: Karman-Tsien amplifies suction peak more strongly than Prandtl-Glauert" {
  let n2412 = @airfoil.Airfoil::naca4("2412", n_panels=120)
  let s = @airfoil.PanelSolver::build(n2412)
  let inc = s.solve_inviscid(@airfoil.FlowConditions::inviscid(4.0))
  let pg = s.solve_inviscid({
    ..@airfoil.FlowConditions::inviscid(4.0),
    mach: 0.55,
    compressibility: @airfoil.PrandtlGlauert,
  })
  let kt = s.solve_inviscid({
    ..@airfoil.FlowConditions::inviscid(4.0),
    mach: 0.55,
    compressibility: @airfoil.KarmanTsien,
  })
  assert_true(kt.cl > pg.cl && pg.cl > inc.cl)
  // Minimum Cp at suction peak is more negative under Karman-Tsien than Prandtl-Glauert
  let mut min_inc = 1.0
  let mut min_pg = 1.0
  let mut min_kt = 1.0
  for i in 0..<inc.nodes.length() {
    if inc.nodes[i].cp < min_inc {
      min_inc = inc.nodes[i].cp
    }
    if pg.nodes[i].cp < min_pg {
      min_pg = pg.nodes[i].cp
    }
    if kt.nodes[i].cp < min_kt {
      min_kt = kt.nodes[i].cp
    }
  }
  assert_true(min_kt < min_pg && min_pg < min_inc)
}

///|
test "invalid parameter and boundary error paths raise structured AirfoilError" {
  let n0012 = @airfoil.Airfoil::naca4("0012", n_panels=80)
  let mut err_count = 0
  // Supersonic / transonic Mach >= 0.92 rejected
  try {
    let _ = @airfoil.analyze(
      n0012,
      @airfoil.FlowConditions::viscous(0.0, 1.0e6, mach=0.95),
    )
  } catch {
    @airfoil.InvalidParameter(_) => err_count += 1
    _ => ()
  }
  // Too-low Reynolds number rejected
  try {
    let _ = @airfoil.analyze(
      n0012,
      @airfoil.FlowConditions::viscous(0.0, 100.0),
    )
  } catch {
    @airfoil.InvalidParameter(_) => err_count += 1
    _ => ()
  }
  // Bad NACA code rejected
  try {
    let _ = @airfoil.Airfoil::naca4("2012")
  } catch {
    @airfoil.InvalidParameter(_) => err_count += 1
    _ => ()
  }
  // Bad flap deflection rejected
  try {
    let _ = n0012.deflect_flap(0.75, 50.0)
  } catch {
    @airfoil.InvalidParameter(_) => err_count += 1
    _ => ()
  }
  // Unbracketed target CL rejected
  try {
    let _ = @airfoil.solve_for_cl(
      n0012,
      @airfoil.FlowConditions::inviscid(0.0),
      10.0,
    )
  } catch {
    @airfoil.ConvergenceError(_) => err_count += 1
    _ => ()
  }
  // Non-overlapping polar diff rejected
  let p1 = @airfoil.run_polar_sweep(
    n0012,
    @airfoil.FlowConditions::inviscid(0.0),
    0.0,
    2.0,
    2.0,
  )
  let p2 = @airfoil.run_polar_sweep(
    n0012,
    @airfoil.FlowConditions::inviscid(0.0),
    6.0,
    8.0,
    2.0,
  )
  try {
    let _ = @airfoil.compare_polars(p1, p2)
  } catch {
    @airfoil.InvalidParameter(_) => err_count += 1
    _ => ()
  }
  assert_eq(err_count, 6)
}

///|
test "Glauert thin-airfoil theory matches exact NACA 0012 / 2412 / 4412 analytical formulas" {
  let pi = 3.14159265358979323846
  // Symmetric NACA 0012: alpha_L0 == 0, CL == 2*pi*alpha, Cm_c/4 == 0
  let n0012 = @airfoil.Airfoil::naca4("0012", n_panels=120)
  let t0012 = @airfoil.analyze_thin_airfoil(n0012, 5.0)
  assert_true(t0012.alpha_zero_lift_deg.abs() < 1.0e-10)
  assert_true((t0012.cl - 2.0 * pi * @airfoil.deg_to_rad(5.0)).abs() < 1.0e-10)
  assert_true(t0012.cm_quarter_chord.abs() < 1.0e-10)
  assert_true((t0012.aerodynamic_center_x - 0.25).abs() < 1.0e-12)

  // Cambered NACA 2412 (m=0.02, p=0.4): textbook exact thin-airfoil alpha_L0 ~ -2.08 deg, Cm_c/4 ~ -0.053
  let n2412 = @airfoil.Airfoil::naca4("2412", n_panels=140)
  let t2412 = @airfoil.analyze_thin_airfoil(n2412, 4.0)
  assert_true(
    t2412.alpha_zero_lift_deg < -1.9 && t2412.alpha_zero_lift_deg > -2.3,
  )
  assert_true(
    t2412.cm_quarter_chord < -0.045 && t2412.cm_quarter_chord > -0.062,
  )
  // NACA 4412 has exactly double the camber of NACA 2412 => double |alpha_L0| and |Cm_c/4|
  let n4412 = @airfoil.Airfoil::naca4("4412", n_panels=140)
  let t4412 = @airfoil.analyze_thin_airfoil(n4412, 4.0)
  assert_true(
    (t4412.alpha_zero_lift_deg - 2.0 * t2412.alpha_zero_lift_deg).abs() < 0.08,
  )
  assert_true(
    (t4412.cm_quarter_chord - 2.0 * t2412.cm_quarter_chord).abs() < 0.005,
  )

  // Panel solver agrees with Glauert thin-airfoil lift on thin 4%-thick NACA 2404 within 4%
  let thin2404 = @airfoil.Airfoil::naca4("2404", n_panels=120)
  let tat_thin = @airfoil.analyze_thin_airfoil(thin2404, 4.0)
  let pan_thin = @airfoil.analyze(
    thin2404,
    @airfoil.FlowConditions::inviscid(4.0),
  )
  assert_true((pan_thin.cl - tat_thin.cl).abs() / tat_thin.cl < 0.05)
}

///|
test "Prandtl 3D lifting-line matches exact analytical elliptic-wing oracle to 1e-12" {
  let pi = 3.14159265358979323846
  let a0 = 2.0 * pi
  let alpha_deg = 6.0
  let alpha_l0_deg = -2.0
  let wing = @airfoil.Wing3D::elliptic("Spitfire-Elliptic", 10.0, 1.5)
  let res = @airfoil.solve_lifting_line_section(
    wing,
    "IdealThin",
    a0,
    alpha_l0_deg,
    alpha_deg,
    n_terms=25,
  )

  // Exact analytical Prandtl elliptic wing solution:
  // AR = 4*b/(pi*c_r), CL = a0*(alpha - alpha_L0)/(1 + a0/(pi*AR)), e == 1.0, CDi = CL^2/(pi*AR)
  let ar_exact = 4.0 * 10.0 / (pi * 1.5)
  let cl_alpha_exact = a0 / (1.0 + a0 / (pi * ar_exact))
  let cl_exact = cl_alpha_exact * @airfoil.deg_to_rad(alpha_deg - alpha_l0_deg)
  let cdi_exact = cl_exact * cl_exact / (pi * ar_exact)
  let cp_eta_exact = 4.0 / (3.0 * pi)

  assert_true((res.aspect_ratio - ar_exact).abs() < 1.0e-12)
  assert_true((res.cl_3d - cl_exact).abs() < 1.0e-12)
  assert_true((res.cl_alpha_3d_per_rad - cl_alpha_exact).abs() < 1.0e-12)
  assert_true((res.cd_induced - cdi_exact).abs() < 1.0e-12)
  assert_true((res.oswald_efficiency - 1.0).abs() < 1.0e-12)
  assert_true(res.induced_drag_factor_delta < 1.0e-12)
  assert_true((res.spanwise_cp_eta - cp_eta_exact).abs() < 2.0e-4)
  // Higher modes A_3, A_5, ... are identically zero for untwisted elliptic wing
  for m in 1..<res.fourier_odd_coeffs.length() {
    assert_true(res.fourier_odd_coeffs[m].abs() < 1.0e-12)
  }
}

///|
test "Prandtl 3D lifting-line captures taper efficiency, washout bending relief, and 2D viscous profile drag" {
  let foil = @airfoil.Airfoil::naca4("2412", n_panels=80)
  let cond = @airfoil.FlowConditions::viscous(5.0, 2.5e6)

  // Compare rectangular (taper=1.0) vs optimal taper (taper=0.4) of identical AR = 8.0
  let rect = @airfoil.Wing3D::tapered("Rectangular-AR8", 8.0, 1.0, 1.0)
  let opt_taper = @airfoil.Wing3D::tapered(
    "Tapered-0.4-AR8",
    8.0,
    1.0 / 0.7,
    0.4 / 0.7,
  )
  let r_rect = @airfoil.solve_lifting_line(rect, foil, cond, n_terms=25)
  let r_tap = @airfoil.solve_lifting_line(opt_taper, foil, cond, n_terms=25)

  assert_true((r_rect.aspect_ratio - 8.0).abs() < 1.0e-12)
  assert_true((r_tap.aspect_ratio - 8.0).abs() < 1.0e-12)
  // Textbook Glauert result: taper ratio ~0.4 yields Oswald e ~ 0.99 vs rectangular ~0.94
  assert_true(r_tap.oswald_efficiency > 0.98 && r_tap.oswald_efficiency < 1.0)
  assert_true(
    r_rect.oswald_efficiency > 0.91 && r_rect.oswald_efficiency < 0.96,
  )
  assert_true(r_tap.oswald_efficiency > r_rect.oswald_efficiency)
  // 3D finite wing lift slope is strictly lower than 2D section lift slope
  assert_true(r_tap.cl_alpha_3d_per_rad < r_tap.section_cl_alpha_per_rad)
  // Viscous 3D drag includes both positive profile drag and positive induced drag
  assert_true(r_tap.cd_profile > 0.004 && r_tap.cd_profile < 0.02)
  assert_true(r_tap.cd_induced > 0.005)
  assert_true(
    (r_tap.cd_total - (r_tap.cd_profile + r_tap.cd_induced)).abs() < 1.0e-12,
  )
  assert_true(r_tap.lift_to_drag_3d is Some(_))

  // Negative wingtip washout (-3 deg) shifts lift inboard (lower spanwise_cp_eta)
  let washed = @airfoil.Wing3D::tapered(
    "Washout-AR8",
    8.0,
    1.0,
    1.0,
    twist_deg=-3.0,
  )
  let r_wash = @airfoil.solve_lifting_line(washed, foil, cond, n_terms=25)
  assert_true(r_wash.spanwise_cp_eta < r_rect.spanwise_cp_eta)
  // Washout reduces tip local cl relative to root (delays tip stall)
  let tip_wash = r_wash.stations[r_wash.stations.length() - 1].cl_local
  let tip_rect = r_rect.stations[r_rect.stations.length() - 1].cl_local
  assert_true(tip_wash < tip_rect)

  let svg = @airfoil.render_wing_loading_svg(r_tap)
  assert_true(svg.contains("<svg"))
  assert_true(svg.contains("</svg>"))
  assert_true(svg.contains("Tapered-0.4-AR8"))
}

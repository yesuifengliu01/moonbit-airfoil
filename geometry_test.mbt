///|
test "NACA 4-digit geometry matches exact Abbott & von Doenhoff thickness and camber" {
  let n0012 = @airfoil.Airfoil::naca4("0012", n_panels=160)
  let m0012 = n0012.metrics()
  assert_true(n0012.validate().valid)
  assert_true((m0012.max_thickness - 0.12).abs() < 5.0e-4)
  assert_true((m0012.max_thickness_x - 0.30).abs() < 0.01)
  assert_true(m0012.max_camber.abs() < 1.0e-9)
  assert_true(m0012.is_closed)
  // Exact NACA 4-digit LE radius: r_LE = 1.1019 * t^2 = 1.1019 * 0.0144 = 0.015867
  assert_true((m0012.leading_edge_radius - 0.015867).abs() < 1.5e-3)

  let n2412 = @airfoil.Airfoil::naca4("2412", n_panels=160)
  let m2412 = n2412.metrics()
  assert_true(n2412.validate().valid)
  assert_true((m2412.max_thickness - 0.12).abs() < 8.0e-4)
  assert_true((m2412.max_camber - 0.02).abs() < 5.0e-4)
  assert_true((m2412.max_camber_x - 0.40).abs() < 0.02)
}

///|
test "NACA 5-digit standard 23012 and reflex 24112 generate valid contours" {
  let n23012 = @airfoil.Airfoil::naca5("23012", n_panels=140)
  let m = n23012.metrics()
  assert_true(n23012.validate().valid)
  assert_true((m.max_thickness - 0.12).abs() < 1.0e-3)
  // NACA 23012 has ~1.84% max camber near x/c ~ 0.15
  assert_true((m.max_camber - 0.0184).abs() < 1.5e-3)
  assert_true((m.max_camber_x - 0.15).abs() < 0.03)

  let n24112 = @airfoil.Airfoil::naca5("24112", n_panels=140)
  assert_true(n24112.validate().valid)
}

///|
test "Joukowsky and Karman-Trefftz conformal airfoils satisfy exact analytical properties" {
  // Symmetric Joukowsky at alpha = 0 has Cl = 0 and Cm = 0
  let sym = @airfoil.joukowsky_exact(-0.08, 0.0, 0.0, n_panels=120)
  assert_true(sym.cl.abs() < 1.0e-12)
  assert_true(sym.cm_quarter_chord.abs() < 1.0e-4)
  // At alpha = 5 deg, thin airfoil approx is 2*pi*sin(5 deg) = 0.5476; thick Joukowsky is slightly higher (~1.08x)
  let sym5 = @airfoil.joukowsky_exact(-0.08, 0.0, 5.0, n_panels=120)
  assert_true(sym5.cl > 0.57 && sym5.cl < 0.62)
  // Cambered Joukowsky has positive Cl at alpha = 0 and nose-down (negative) Cm_c/4
  let cam = @airfoil.joukowsky_exact(-0.08, 0.06, 0.0, n_panels=120)
  assert_true(cam.cl > 0.35 && cam.cl < 0.45)
  assert_true(cam.cm_quarter_chord < -0.05)
  // Karman-Trefftz with finite 12 deg trailing edge angle
  let kt = @airfoil.Airfoil::karman_trefftz(
    -0.08,
    0.05,
    te_angle_deg=12.0,
    n_panels=120,
  )
  let mkt = kt.metrics()
  assert_true(kt.validate().valid)
  assert_true((mkt.trailing_edge_angle_deg - 12.0).abs() < 2.5)
}

///|
test "repanel_cosine, scale_thickness_camber, and deflect_flap preserve validity" {
  let n2412 = @airfoil.Airfoil::naca4("2412", n_panels=80)
  let repaneled = n2412.repanel_cosine(160)
  assert_eq(repaneled.points.length(), 161)
  assert_true(repaneled.validate().valid)

  let thick = n2412.scale_thickness_camber(
    thickness_scale=1.5,
    camber_scale=2.0,
  )
  let mt = thick.metrics()
  assert_true(thick.validate().valid)
  assert_true((mt.max_thickness - 0.18).abs() < 1.5e-3)
  assert_true((mt.max_camber - 0.04).abs() < 1.0e-3)

  let flapped = n2412.deflect_flap(0.75, 10.0)
  assert_true(flapped.validate().valid)
  // Trailing edge moved downward (negative y)
  assert_true(flapped.points[0].y < -0.03)
}

///|
test "symmetric airfoil antisymmetry: CL(-a) == -CL(+a), CM(-a) == -CM(+a), CD(-a) == CD(+a)" {
  let foil = @airfoil.Airfoil::naca4("0012", n_panels=100)
  let solver = @airfoil.PanelSolver::build(foil)
  let rp_inv = solver.solve(@airfoil.FlowConditions::inviscid(5.0))
  let rm_inv = solver.solve(@airfoil.FlowConditions::inviscid(-5.0))
  assert_true((rp_inv.cl + rm_inv.cl).abs() < 1.0e-12)
  assert_true(
    (rp_inv.cm_quarter_chord + rm_inv.cm_quarter_chord).abs() < 1.0e-12,
  )
  assert_true((rp_inv.cl_circulation + rm_inv.cl_circulation).abs() < 1.0e-12)

  let rp_v = solver.solve(@airfoil.FlowConditions::viscous(4.0, 1.5e6))
  let rm_v = solver.solve(@airfoil.FlowConditions::viscous(-4.0, 1.5e6))
  assert_true((rp_v.cl + rm_v.cl).abs() < 1.0e-8)
  assert_true((rp_v.cd - rm_v.cd).abs() < 1.0e-8)
  assert_true((rp_v.cm_quarter_chord + rm_v.cm_quarter_chord).abs() < 1.0e-8)
}

///|
test "rigid-body translation, scaling, and rotation invariance via normalize_chord" {
  let base = @airfoil.Airfoil::naca4("2412", n_panels=100)
  let cond = @airfoil.FlowConditions::inviscid(4.5)
  let ref_res = @airfoil.analyze(base.normalize_chord(), cond)

  // Apply arbitrary rigid transform: scale=37.5, rotate=+23 deg, translate=(-12.4, +8.7)
  let ang = @airfoil.deg_to_rad(23.0)
  let c = @math.cos(ang)
  let s = @math.sin(ang)
  let pts : Array[@airfoil.Point2D] = []
  for p in base.points {
    let sx = p.x * 37.5
    let sy = p.y * 37.5
    pts.push({ x: sx * c - sy * s - 12.4, y: sx * s + sy * c + 8.7, })
  }
  let transformed : @airfoil.Airfoil = {
    name: "RigidTransformed",
    points: pts,
  }
  let restored = transformed.normalize_chord()
  let res = @airfoil.analyze(restored, cond)
  assert_true((res.cl - ref_res.cl).abs() < 1.0e-9)
  assert_true((res.cm_quarter_chord - ref_res.cm_quarter_chord).abs() < 1.0e-9)
}

///|
test "panel refinement convergence: Joukowsky lift error shrinks monotonically across 40 -> 80 -> 160 panels" {
  let exact = @airfoil.joukowsky_exact(-0.08, 0.05, 5.0, n_panels=160)
  let cond = @airfoil.FlowConditions::inviscid(5.0)
  let errs : Array[Double] = []
  for np in [40, 80, 160] {
    let foil = @airfoil.Airfoil::joukowsky(-0.08, 0.05, n_panels=np)
    let res = @airfoil.analyze(foil, cond)
    errs.push((res.cl - exact.cl).abs())
  }
  assert_true(errs[1] < errs[0])
  assert_true(errs[2] < errs[1])
  assert_true(errs[2] < 0.015)
}

///|
test "critical Mach number decreases monotonically with airfoil thickness (0009 -> 0012 -> 0015 -> 0018)" {
  let cond = @airfoil.FlowConditions::inviscid(0.0)
  let mcrs : Array[Double] = []
  for code in ["0009", "0012", "0015", "0018"] {
    let foil = @airfoil.Airfoil::naca4(code, n_panels=100)
    let res = @airfoil.analyze(foil, cond)
    match res.critical_mach {
      Some(m) => mcrs.push(m)
      None => fail("expected critical_mach for NACA \{code}")
    }
  }
  assert_true(mcrs[0] > mcrs[1])
  assert_true(mcrs[1] > mcrs[2])
  assert_true(mcrs[2] > mcrs[3])
  assert_true(mcrs[1] > 0.72 && mcrs[1] < 0.80)
}

///|
test "reflex NACA 5-digit airfoil (24112) produces higher Cm_c/4 than standard NACA 24012" {
  let std_foil = @airfoil.Airfoil::naca5("24012", n_panels=120)
  let reflex_foil = @airfoil.Airfoil::naca5("24112", n_panels=120)
  let cond = @airfoil.FlowConditions::inviscid(2.0)
  let r_std = @airfoil.analyze(std_foil, cond)
  let r_ref = @airfoil.analyze(reflex_foil, cond)
  assert_true(r_std.cm_quarter_chord < -0.01)
  assert_true(r_ref.cm_quarter_chord > 0.0)
  assert_true(r_ref.cm_quarter_chord > r_std.cm_quarter_chord + 0.018)
}

///|
test "symmetric airfoil positive and negative plain flap deflections are exact antisymmetric" {
  let base = @airfoil.Airfoil::naca4("0012", n_panels=100)
  let f_pos = base.deflect_flap(0.75, 10.0)
  let f_neg = base.deflect_flap(0.75, -10.0)
  let cond = @airfoil.FlowConditions::inviscid(0.0)
  let r_pos = @airfoil.analyze(f_pos, cond)
  let r_neg = @airfoil.analyze(f_neg, cond)
  assert_true(r_pos.cl > 0.4)
  assert_true((r_pos.cl + r_neg.cl).abs() < 1.0e-8)
  assert_true((r_pos.cm_quarter_chord + r_neg.cm_quarter_chord).abs() < 1.0e-8)
}

///|
test "solve_for_cl converges accurately across negative, zero, and positive target CL in viscous and inviscid modes" {
  let foil = @airfoil.Airfoil::naca4("2412", n_panels=90)
  for target in [-0.3, 0.0, 0.5, 0.95] {
    let r_inv = @airfoil.solve_for_cl(
      foil,
      @airfoil.FlowConditions::inviscid(0.0),
      target,
    )
    assert_true((r_inv.cl - target).abs() < 1.0e-4)
  }
  let r_v = @airfoil.solve_for_cl(
    foil,
    @airfoil.FlowConditions::viscous(0.0, 2.0e6),
    0.65,
  )
  assert_true((r_v.cl - 0.65).abs() < 5.0e-4)
  assert_true(r_v.converged)
}

///|
test "Selig and Lednicer DAT writer round-trip preserves aerodynamic CL within 1e-5" {
  let orig = @airfoil.Airfoil::naca4("2412", n_panels=100)
  let cond = @airfoil.FlowConditions::inviscid(3.5)
  let r_orig = @airfoil.analyze(orig, cond)

  let selig_text = orig.to_selig_dat(decimals=8)
  let (from_s, fmt_s) = @airfoil.Airfoil::from_dat(selig_text)
  assert_eq(fmt_s, @airfoil.Selig)
  let r_s = @airfoil.analyze(from_s, cond)
  assert_true((r_s.cl - r_orig.cl).abs() < 2.0e-6)

  let led_text = orig.to_lednicer_dat(decimals=8)
  let (from_l, fmt_l) = @airfoil.Airfoil::from_dat(led_text)
  assert_eq(fmt_l, @airfoil.Lednicer)
  let r_l = @airfoil.analyze(from_l, cond)
  assert_true((r_l.cl - r_orig.cl).abs() < 2.0e-6)
}

///|
test "extreme Reynolds envelope (Re = 6e4 LSB to Re = 2e7 high-Re) maintains physical drag decay" {
  let foil = @airfoil.Airfoil::naca4("2412", n_panels=100)
  let solver = @airfoil.PanelSolver::build(foil)
  let r_low = solver.solve(@airfoil.FlowConditions::viscous(2.0, 6.0e4))
  let r_mid = solver.solve(@airfoil.FlowConditions::viscous(2.0, 1.0e6))
  let r_high = solver.solve(@airfoil.FlowConditions::viscous(2.0, 2.0e7))
  assert_true(r_low.cd > r_mid.cd)
  assert_true(r_mid.cd > r_high.cd)
  assert_true(r_high.cd > 0.002 && r_low.cd < 0.08)
  // Low-Re natural laminar flow typically triggers a laminar separation bubble
  match r_low.upper_bl {
    Some(ub) =>
      assert_true(ub.laminar_separation_bubble || ub.transition_x is Some(_))
    None => fail("expected upper_bl")
  }
}

///|
test "3D wing aspect ratio sweep converges monotonically toward 2D section lift slope" {
  let foil = @airfoil.Airfoil::naca4("2412", n_panels=72)
  let cond = @airfoil.FlowConditions::inviscid(4.0)
  let slopes : Array[Double] = []
  let cdis : Array[Double] = []
  for ar in [4.0, 8.0, 16.0, 40.0] {
    let wing = @airfoil.Wing3D::elliptic(
      "AR-\{ar}",
      ar * 0.25 * 3.141592653589793,
      1.0,
    )
    let res = @airfoil.solve_lifting_line(wing, foil, cond, n_terms=15)
    slopes.push(res.cl_alpha_3d_per_rad)
    cdis.push(res.cd_induced)
  }
  assert_true(slopes[0] < slopes[1])
  assert_true(slopes[1] < slopes[2])
  assert_true(slopes[2] < slopes[3])
  assert_true(cdis[0] > cdis[1])
  assert_true(cdis[1] > cdis[2])
  assert_true(cdis[2] > cdis[3])
}

///|
test "multi-element uniform coordinate scaling leaves CL and CM invariant to 1e-12" {
  let elems1 = @airfoil.multi_element_slotted_flap(flap_deflection_deg=18.0)
  let cond = @airfoil.FlowConditions::inviscid(4.0)
  let r1 = @airfoil.analyze_multi_element(
    elems1,
    cond,
    ref_chord=1.0,
    ref_x_moment=0.25,
  )

  let k = 2.5
  let elems2 : Array[@airfoil.AirfoilElement] = []
  for e in elems1 {
    elems2.push({ ..e, scale: e.scale * k, dx: e.dx * k, dy: e.dy * k, })
  }
  let r2 = @airfoil.analyze_multi_element(
    elems2,
    cond,
    ref_chord=k,
    ref_x_moment=0.25 * k,
  )
  assert_true((r1.cl_total - r2.cl_total).abs() < 1.0e-12)
  assert_true((r1.cm_total - r2.cm_total).abs() < 1.0e-12)
}

///|
test "zero-sigma tolerance budget reproduces nominal aerodynamics with zero spread" {
  let foil = @airfoil.Airfoil::naca4("2412", n_panels=64)
  let cond = @airfoil.FlowConditions::viscous(3.0, 1.5e6)
  let zero_budget : @airfoil.AeroToleranceBudget = {
    thickness_sigma_frac: 0.0,
    camber_sigma_frac: 0.0,
    alpha_sigma_deg: 0.0,
    ncrit_sigma: 0.0,
    roughness_trip_prob: 0.0,
    roughness_xtr: 0.1,
  }
  let mc = @airfoil.run_monte_carlo_tolerance(
    foil,
    cond,
    budget=zero_budget,
    n_trials=8,
    seed=42UL,
  )
  assert_eq(mc.trials_converged, 8)
  assert_eq(mc.roughness_trip_count, 0)
  assert_true(mc.cl_dist.std_dev < 1.0e-10)
  assert_true(mc.cd_dist.std_dev < 1.0e-10)
  assert_true((mc.cl_dist.mean - mc.nominal_cl).abs() < 1.0e-9)
}

///|
test "SVG and HTML renderers XML-escape unsafe characters in airfoil names" {
  let base = @airfoil.Airfoil::naca4("0012", n_panels=60)
  let evil : @airfoil.Airfoil = { ..base, name: "NACA <0012> & \"Test\"", }
  let cond = @airfoil.FlowConditions::viscous(2.0, 1.0e6)
  let res = @airfoil.analyze(evil, cond)
  let polar = @airfoil.run_polar_sweep(evil, cond, 0.0, 4.0, 2.0)
  let cert = @airfoil.audit_aero_result(evil, res)
  let svg_cp = @airfoil.render_airfoil_cp_svg(evil, res)
  let svg_pol = @airfoil.render_polar_svg(polar)
  let html = @airfoil.render_html_report(evil, res, polar, cert)
  assert_true(svg_cp.contains("&lt;0012&gt;"))
  assert_true(svg_cp.contains("&amp;"))
  assert_false(svg_cp.contains("<0012>"))
  assert_true(svg_pol.contains("&lt;0012&gt;"))
  assert_true(html.contains("&lt;0012&gt;"))
}

///|
test "DAT parser rejects malformed inputs with 1-based ParseError line diagnostics" {
  let bad_cases = [
    "", "   \n\t\n  ", "HeaderOnly\n", "TooFew\n1.0 0.0\n0.5 0.1\n0.0 0.0\n1.0 0.0\n",
    "BadNumber\n1.0 0.0\n0.5 abc\n0.0 0.0\n0.5 -0.1\n1.0 0.0\n1.0 0.0\n", "SingleCol\n1.0 0.0\n0.5\n0.0 0.0\n0.5 -0.1\n1.0 0.0\n1.0 0.0\n",
    "BadLednicer\n3. 3.\n0.0 0.0\n1.0 0.0\n\n0.0 0.0\n1.0 0.0\n",
  ]
  for txt in bad_cases {
    let mut caught = false
    try {
      let _ = @airfoil.Airfoil::from_dat(txt)
    } catch {
      @airfoil.ParseError(line, _) => {
        assert_true(line >= 1)
        caught = true
      }
      @airfoil.GeometryError(_) => caught = true
      _ => ()
    }
    assert_true(caught)
  }
  // Single UTF-8 BOM + CRLF + comments parse cleanly
  let base = @airfoil.Airfoil::naca4("0012", n_panels=60)
  let bom_crlf = "\u{FEFF}" + base.to_selig_dat().replace(old="\n", new="\r\n")
  let (parsed, _) = @airfoil.Airfoil::from_dat(bom_crlf)
  assert_true(parsed.validate().valid)
}

///|
test "FlowConditions validation rejects out-of-range Reynolds, Mach, alpha, xtr, Ncrit, and relaxation" {
  let base = @airfoil.FlowConditions::viscous(2.0, 1.0e6)
  let invalid_flows : Array[@airfoil.FlowConditions] = [
    { ..base, reynolds: -100.0, },
    { ..base, reynolds: 0.0, },
    { ..base, mach: -0.1, },
    { ..base, mach: 0.95, },
    { ..base, alpha_deg: 65.0, },
    { ..base, xtr_upper: -0.05, },
    { ..base, xtr_lower: 1.2, },
    { ..base, ncrit: 0.01, },
    { ..base, ncrit: 25.0, },
    { ..base, max_viscous_iter: 0, },
    { ..base, relaxation: 0.0, },
    { ..base, relaxation: 1.5, },
  ]
  for fc in invalid_flows {
    let mut caught = false
    fc.validate() catch {
      @airfoil.InvalidParameter(_) => caught = true
      _ => ()
    }
    assert_true(caught)
  }
  // Mack turbulence conversion rejects non-positive or > 50% turbulence intensity
  let mut bad_tu = false
  try {
    let _ = @airfoil.ncrit_from_turbulence(0.0)
  } catch {
    @airfoil.InvalidParameter(_) => bad_tu = true
    _ => ()
  }
  assert_true(bad_tu)
}

///|
test "geometry, CST, multi-element, 3D wing, and tolerance APIs reject invalid parameters cleanly" {
  let expect_err = fn(f : () -> Unit raise @airfoil.AirfoilError) -> Bool {
    try {
      f()
      false
    } catch {
      _ => true
    }
  }
  assert_true(
    expect_err(() => {
      let _ = @airfoil.Airfoil::naca4("0000")
    }),
  )
  assert_true(
    expect_err(() => {
      let _ = @airfoil.Airfoil::naca4("2012")
    }),
  )
  assert_true(
    expect_err(() => {
      let _ = @airfoil.Airfoil::naca4("123")
    }),
  )
  assert_true(
    expect_err(() => {
      let _ = @airfoil.Airfoil::naca5("29012")
    }),
  )
  assert_true(
    expect_err(() => {
      let _ = @airfoil.Airfoil::joukowsky(0.05, 0.0)
    }),
  )
  assert_true(
    expect_err(() => {
      let _ = @airfoil.Airfoil::karman_trefftz(-0.08, 0.0, te_angle_deg=95.0)
    }),
  )
  let n0012 = @airfoil.Airfoil::naca4("0012", n_panels=60)
  assert_true(
    expect_err(() => {
      let _ = n0012.repanel_cosine(8)
    }),
  )
  assert_true(
    expect_err(() => {
      let _ = n0012.deflect_flap(0.05, 10.0)
    }),
  )
  assert_true(
    expect_err(() => {
      let _ = n0012.deflect_flap(0.75, 80.0)
    }),
  )
  assert_true(
    expect_err(() => {
      let _ = @airfoil.CstAirfoil::new("bad", [], [-0.1])
    }),
  )
  assert_true(
    expect_err(() => {
      let _ = @airfoil.fit_cst(n0012, order=1)
    }),
  )
  assert_true(
    expect_err(() => {
      let _ = @airfoil.fit_cst(n0012, order=20)
    }),
  )
  assert_true(
    expect_err(() => {
      let _ = @airfoil.MultiElementSolver::build([])
    }),
  )
  assert_true(
    expect_err(() => {
      let _ = @airfoil.Wing3D::tapered("bad", -5.0, 1.0, 0.5)
    }),
  )
  assert_true(
    expect_err(() => {
      let _ = @airfoil.Wing3D::elliptic("bad", 10.0, 0.0)
    }),
  )
  assert_true(
    expect_err(() => {
      let _ = @airfoil.run_tolerance_sensitivity(
        n0012,
        @airfoil.FlowConditions::inviscid(2.0),
      )
    }),
  )
  assert_true(
    expect_err(() => {
      let _ = @airfoil.run_monte_carlo_tolerance(
        n0012,
        @airfoil.FlowConditions::viscous(2.0, 1.0e6),
        n_trials=2,
      )
    }),
  )
  assert_true(
    expect_err(() => {
      let _ = @airfoil.optimize_airfoil_ld(
        @airfoil.CstAirfoil::supercritical_preset(),
        @airfoil.FlowConditions::inviscid(2.0),
      )
    }),
  )
}

///|
test "JSON API returns structured error envelopes for malformed options and unknown models" {
  let bad1 = @airfoil.analyze_json("naca2412", "{not valid json")
  assert_true(bad1.contains("\"ok\":false"))
  assert_true(bad1.contains("moonbit.airfoil.v1"))

  let bad2 = @airfoil.analyze_json(
    "naca2412", "{\"compressibility\":\"hypersonic\"}",
  )
  assert_true(bad2.contains("\"ok\":false"))

  let bad3 = @airfoil.analyze_json(
    "naca2412", "{\"transition_model\":\"unknown_tr\"}",
  )
  assert_true(bad3.contains("\"ok\":false"))

  let bad4 = @airfoil.analyze_json("nonexistent_benchmark_xyz", "{}")
  assert_true(bad4.contains("\"ok\":false"))

  // Valid transition_model & ncrit options succeed cleanly
  let good = @airfoil.analyze_json(
    "naca2412", "{\"alpha_deg\":3.0,\"reynolds\":1500000,\"ncrit\":7.5,\"transition_model\":\"en\"}",
  )
  assert_true(good.contains("\"ok\":true"))
  assert_true(good.contains("\"max_n_factor\""))
}

///|
test "scale_thickness_camber scales maximum thickness and camber accurately" {
  let base = @airfoil.Airfoil::naca4("2412", n_panels=120)
  let m0 = base.metrics()
  let thick = base.scale_thickness_camber(thickness_scale=1.5, camber_scale=0.5)
  let m1 = thick.metrics()
  assert_true((m1.max_thickness / m0.max_thickness - 1.5).abs() < 0.03)
  assert_true((m1.max_camber / m0.max_camber - 0.5).abs() < 0.05)
  assert_true(thick.validate().valid)
}

///|
test "repanel_cosine preserves chord, enclosed area, thickness, and CL across resolutions" {
  let coarse = @airfoil.Airfoil::naca4("2412", n_panels=60)
  let repaneled = coarse.repanel_cosine(140)
  let m0 = coarse.metrics()
  let m1 = repaneled.metrics()
  assert_eq(m1.panel_count, 140)
  assert_true((m1.enclosed_area - m0.enclosed_area).abs() < 5.0e-4)
  assert_true((m1.max_thickness - m0.max_thickness).abs() < 5.0e-4)
  let c = @airfoil.FlowConditions::inviscid(4.0)
  let r0 = @airfoil.analyze(coarse, c)
  let r1 = @airfoil.analyze(repaneled, c)
  assert_true((r0.cl - r1.cl).abs() < 0.015)
}

///|
test "subsonic compressibility increases lift monotonically with Mach and Karman-Tsien exceeds Prandtl-Glauert" {
  let foil = @airfoil.Airfoil::naca4("2412", n_panels=90)
  let solver = @airfoil.PanelSolver::build(foil)
  let r0 = solver.solve(@airfoil.FlowConditions::inviscid(3.0))
  let r_pg3 = solver.solve({
    ..@airfoil.FlowConditions::inviscid(3.0),
    mach: 0.35,
    compressibility: @airfoil.PrandtlGlauert,
  })
  let r_pg6 = solver.solve({
    ..@airfoil.FlowConditions::inviscid(3.0),
    mach: 0.60,
    compressibility: @airfoil.PrandtlGlauert,
  })
  let r_kt6 = solver.solve({
    ..@airfoil.FlowConditions::inviscid(3.0),
    mach: 0.60,
    compressibility: @airfoil.KarmanTsien,
  })
  assert_true(r_pg3.cl > r0.cl)
  assert_true(r_pg6.cl > r_pg3.cl)
  assert_true(r_kt6.cl > r_pg6.cl)
}

///|
test "cp_critical_isentropic equals 0 at M=1 and compute_critical_mach handles positive Cp" {
  assert_true(@airfoil.cp_critical_isentropic(1.0).abs() < 1.0e-12)
  assert_true(@airfoil.cp_critical_isentropic(0.7) < -0.7)
  assert_true(
    @airfoil.cp_critical_isentropic(0.5) < @airfoil.cp_critical_isentropic(0.7),
  )
  assert_eq(@airfoil.compute_critical_mach(0.1, @airfoil.KarmanTsien), None)
  assert_eq(@airfoil.compute_critical_mach(0.0, @airfoil.PrandtlGlauert), None)
  let m_hi = @airfoil.compute_critical_mach(-0.4, @airfoil.KarmanTsien)
  let m_lo = @airfoil.compute_critical_mach(-1.2, @airfoil.KarmanTsien)
  match (m_hi, m_lo) {
    (Some(a), Some(b)) => assert_true(a > b && b > 0.45 && a < 0.85)
    _ => fail("expected Some critical Mach numbers")
  }
}

///|
test "viscous-inviscid coupling reduces lift (decambering) relative to inviscid potential flow" {
  let foil = @airfoil.Airfoil::naca4("2412", n_panels=100)
  let solver = @airfoil.PanelSolver::build(foil)
  let r_inv = solver.solve(@airfoil.FlowConditions::inviscid(5.0))
  let r_unc = solver.solve(
    @airfoil.FlowConditions::viscous(5.0, 1.0e6, coupled=false),
  )
  let r_cpl = solver.solve(
    @airfoil.FlowConditions::viscous(5.0, 1.0e6, coupled=true),
  )
  assert_true((r_unc.cl - r_inv.cl).abs() < 1.0e-12)
  assert_true(r_cpl.cl < r_inv.cl - 0.01)
  assert_true(r_cpl.cl > r_inv.cl * 0.80)
  assert_true(r_cpl.converged)
}

///|
test "polar sweep, XFOIL export format, and compare_polars regression gate pass/fail behavior" {
  let f2412 = @airfoil.Airfoil::naca4("2412", n_panels=72)
  let f4412 = @airfoil.Airfoil::naca4("4412", n_panels=72)
  let cond = @airfoil.FlowConditions::viscous(0.0, 1.0e6)
  let p1 = @airfoil.run_polar_sweep(f2412, cond, -2.0, 6.0, 2.0)
  let p2 = @airfoil.run_polar_sweep(f4412, cond, -2.0, 6.0, 2.0)
  assert_eq(p1.points.length(), 5)
  let xfoil_txt = p1.to_xfoil_polar()
  assert_true(xfoil_txt.contains("alpha"))
  assert_true(xfoil_txt.contains("CL"))
  assert_true(xfoil_txt.contains("CD"))
  assert_true(xfoil_txt.contains("CM"))

  let self_diff = @airfoil.compare_polars(p1, p1)
  assert_true(self_diff.passed)
  assert_true(self_diff.max_abs_delta_cl < 1.0e-12)
  assert_true(self_diff.max_abs_delta_cd < 1.0e-12)

  let cross_diff = @airfoil.compare_polars(
    p1,
    p2,
    tol_cl=0.05,
    tol_cd=0.005,
    tol_cm=0.02,
  )
  assert_false(cross_diff.passed)
  assert_true(cross_diff.max_abs_delta_cl > 0.15)
}

///|
test "integrate_wake_drag decays monotonically with Reynolds number and stays positive" {
  let foil = @airfoil.Airfoil::naca4("0012", n_panels=90)
  let solver = @airfoil.PanelSolver::build(foil)
  let r1 = solver.solve(@airfoil.FlowConditions::viscous(0.0, 3.0e5))
  let r2 = solver.solve(@airfoil.FlowConditions::viscous(0.0, 3.0e6))
  match (r1.upper_bl, r1.lower_bl, r2.upper_bl, r2.lower_bl) {
    (Some(u1), Some(l1), Some(u2), Some(l2)) => {
      let w1 = @airfoil.integrate_wake_drag(u1, l1)
      let w2 = @airfoil.integrate_wake_drag(u2, l2)
      assert_true(w1 > w2 && w2 > 0.002)
      assert_true((w1 - r1.cd).abs() / r1.cd < 0.08)
      assert_true((w2 - r2.cd).abs() / r2.cd < 0.08)
    }
    _ => fail("expected boundary layers")
  }
}

///|
test "CstAirfoil rejects crossing upper/lower weights in to_airfoil" {
  let bad = @airfoil.CstAirfoil::new("Crossed", [-0.1, -0.1, -0.1], [
    0.1, 0.1, 0.1,
  ])
  let mut caught = false
  try {
    let _ = bad.to_airfoil(n_panels=40)
  } catch {
    @airfoil.GeometryError(_) => caught = true
    _ => ()
  }
  assert_true(caught)
}

///|
test "optimize_airfoil_ld tracks explicit target_cl while enforcing thickness floor" {
  let base = @airfoil.Airfoil::naca4("0012", n_panels=72)
  let cst0 = @airfoil.fit_cst(base, order=4).cst
  let cond = @airfoil.FlowConditions::viscous(2.0, 1.5e6)
  let opt = @airfoil.optimize_airfoil_ld(
    cst0,
    cond,
    min_thickness=0.105,
    max_abs_cm=0.16,
    target_cl=Some(0.55),
    max_iter=7,
    n_panels=60,
  )
  assert_true((opt.final_cl - 0.55).abs() < (opt.initial_cl - 0.55).abs())
  assert_true((opt.final_cl - 0.55).abs() < 0.08)
  assert_true(opt.final_thickness >= 0.10)
  assert_true(opt.audit_passed)
}

///|
test "Wing3D geometric properties match analytical formulas for rectangular, tapered, and elliptic planforms" {
  let pi = 3.14159265358979323846
  let rect = @airfoil.Wing3D::tapered("Rect", 10.0, 2.0, 2.0)
  assert_true((rect.area() - 20.0).abs() < 1.0e-12)
  assert_true((rect.aspect_ratio() - 5.0).abs() < 1.0e-12)
  assert_true((rect.mean_aerodynamic_chord() - 2.0).abs() < 1.0e-12)

  let tap = @airfoil.Wing3D::tapered("Tap", 12.0, 2.0, 1.0)
  assert_true((tap.area() - 18.0).abs() < 1.0e-12)
  assert_true((tap.aspect_ratio() - 8.0).abs() < 1.0e-12)
  // MAC = (2/3) * 2.0 * (1 + 0.5 + 0.25) / 1.5 = 14/9
  assert_true((tap.mean_aerodynamic_chord() - 14.0 / 9.0).abs() < 1.0e-12)

  let ell = @airfoil.Wing3D::elliptic("Ell", 10.0, 2.0)
  assert_true((ell.area() - 5.0 * pi).abs() < 1.0e-12)
  assert_true(
    (ell.mean_aerodynamic_chord() - 16.0 / (3.0 * pi)).abs() < 1.0e-12,
  )
}

///|
test "MultiElementSolver unit-angle reuse solves sweep across angles with compressibility" {
  let elems = @airfoil.multi_element_slotted_flap(flap_deflection_deg=15.0)
  let solver = @airfoil.MultiElementSolver::build(elems)
  let r0 = solver.solve(@airfoil.FlowConditions::inviscid(0.0))
  let r5 = solver.solve(@airfoil.FlowConditions::inviscid(5.0))
  let r5m = solver.solve({
    ..@airfoil.FlowConditions::inviscid(5.0),
    mach: 0.3,
    compressibility: @airfoil.KarmanTsien,
  })
  assert_true(r5.cl_total > r0.cl_total + 0.45)
  assert_true(r5m.cl_total > r5.cl_total)
  assert_true(r5.streamfunction_residual < 1.0e-11)
}

///|
test "all JSON boundary endpoints return schema-versioned ok envelopes on valid inputs" {
  assert_true(@airfoil.benchmarks_json().contains("cst_supercritical"))
  assert_true(@airfoil.validate_dat_json("naca2412").contains("\"valid\":true"))
  assert_true(
    @airfoil.polar_json(
      "naca0012", "{\"alpha_start_deg\":0,\"alpha_end_deg\":4,\"alpha_step_deg\":2}",
    ).contains("\"ok\":true"),
  )
  assert_true(
    @airfoil.solve_cl_json("naca2412", "{\"target_cl\":0.5,\"viscous\":false}").contains(
      "\"ok\":true",
    ),
  )
  assert_true(
    @airfoil.compare_json(
      "naca2412", "naca2412", "{\"alpha_start_deg\":0,\"alpha_end_deg\":2,\"alpha_step_deg\":2,\"viscous\":false}",
    ).contains("\"passed\":true"),
  )
  assert_true(
    @airfoil.svg_cp_json("naca0012", "{\"viscous\":false}").contains("<svg"),
  )
  assert_true(
    @airfoil.svg_polar_json(
      "naca0012", "{\"alpha_start_deg\":0,\"alpha_end_deg\":4,\"alpha_step_deg\":2,\"viscous\":false}",
    ).contains("<svg"),
  )
  assert_true(
    @airfoil.html_report_json(
      "naca0012", "{\"alpha_start_deg\":0,\"alpha_end_deg\":2,\"alpha_step_deg\":2,\"viscous\":false}",
    ).contains("<!DOCTYPE html>"),
  )
  assert_true(
    @airfoil.xfoil_polar_json(
      "naca0012", "{\"alpha_start_deg\":0,\"alpha_end_deg\":2,\"alpha_step_deg\":2,\"viscous\":false}",
    ).contains("alpha"),
  )
  assert_true(
    @airfoil.inverse_cp_json(
      "naca0012", "naca2412", "{\"alpha_deg\":3.0,\"viscous\":false,\"max_iter\":5}",
    ).contains("\"reduction_ratio\""),
  )
}

///|
test "open trailing edge NACA 0012 passes 6-check physics audit in both inviscid and viscous modes" {
  let foil = @airfoil.Airfoil::naca4("0012", n_panels=100, closed_te=false)
  let m = foil.metrics()
  assert_false(m.is_closed)
  assert_true(m.trailing_edge_gap > 0.001)
  let r_inv = @airfoil.analyze(foil, @airfoil.FlowConditions::inviscid(4.0))
  assert_true(@airfoil.audit_aero_result(foil, r_inv).all_passed)
  let r_v = @airfoil.analyze(foil, @airfoil.FlowConditions::viscous(4.0, 1.5e6))
  assert_true(@airfoil.audit_aero_result(foil, r_v).all_passed)
}

///|
test "airfoil validation detects self-intersecting figure-8 contour and reports valid=false" {
  let fig8 : @airfoil.Airfoil = {
    name: "FigureEight",
    points: [
      { x: 1.0, y: 0.05, },
      { x: 0.5, y: -0.05, },
      { x: 0.0, y: 0.0, },
      { x: 0.5, y: 0.05, },
      { x: 1.0, y: -0.05, },
      { x: 1.0, y: 0.05, },
    ],
  }
  let rep = fig8.validate()
  assert_false(rep.valid)
  let mut caught = false
  try {
    let _ = @airfoil.PanelSolver::build(fig8)
  } catch {
    @airfoil.GeometryError(_) => caught = true
    _ => ()
  }
  assert_true(caught)
}

///|
test "forced boundary-layer transition moves transition point exactly to requested xtr and increases drag" {
  let foil = @airfoil.Airfoil::naca4("0012", n_panels=100)
  let solver = @airfoil.PanelSolver::build(foil)
  let r_nat = solver.solve(@airfoil.FlowConditions::viscous(0.0, 1.5e6))
  let r_trip = solver.solve(
    @airfoil.FlowConditions::viscous(0.0, 1.5e6, xtr_upper=0.08, xtr_lower=0.08),
  )
  assert_true(r_trip.cd > r_nat.cd * 1.2)
  match r_trip.upper_bl {
    Some(ub) => {
      assert_true(ub.forced_trip)
      match ub.transition_x {
        Some(tx) => assert_true((tx - 0.08).abs() < 0.02)
        None => fail("expected forced transition_x")
      }
    }
    None => fail("expected upper_bl")
  }
}

///|
test "Karman-Trefftz exact airfoil metrics reflect requested finite trailing-edge angle" {
  let kt10 = @airfoil.Airfoil::karman_trefftz(
    -0.08,
    0.02,
    te_angle_deg=10.0,
    n_panels=120,
  )
  let kt24 = @airfoil.Airfoil::karman_trefftz(
    -0.08,
    0.02,
    te_angle_deg=24.0,
    n_panels=120,
  )
  let m10 = kt10.metrics()
  let m24 = kt24.metrics()
  assert_true(m24.trailing_edge_angle_deg > m10.trailing_edge_angle_deg + 8.0)
  assert_true((m10.trailing_edge_angle_deg - 10.0).abs() < 4.0)
  assert_true((m24.trailing_edge_angle_deg - 24.0).abs() < 4.0)
}

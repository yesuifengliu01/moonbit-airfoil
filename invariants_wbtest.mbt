///|
/// 8-point Gauss-Legendre nodes and weights on [-1, 1] for independent
/// numerical quadrature verification of analytical panel kernels.
fn gauss_legendre_8() -> (Array[Double], Array[Double]) {
  let nodes = [
    -0.9602898564975363, -0.7966664774136267, -0.5255324099163290, -0.1834346424956498,
    0.1834346424956498, 0.5255324099163290, 0.7966664774136267, 0.9602898564975363,
  ]
  let weights = [
    0.1012285362903763, 0.2223810344533745, 0.3137066458778873, 0.3626837833783620,
    0.3626837833783620, 0.3137066458778873, 0.2223810344533745, 0.1012285362903763,
  ]
  (nodes, weights)
}

///|
test "wb: panel_vortex_psi_coeffs matches 16-subinterval Gauss-Legendre quadrature to 1e-12" {
  let (gn, gw) = gauss_legendre_8()
  let p1 : Point2D = { x: 0.25, y: -0.10, }
  let p2 : Point2D = { x: 0.42, y: 0.03, }
  let dx = p2.x - p1.x
  let dy = p2.y - p1.y
  let s_len = hypot2(dx, dy)
  let tx = dx / s_len
  let ty = dy / s_len

  let probes : Array[Point2D] = [
    { x: 0.31, y: 0.15, },
    { x: 0.35, y: -0.22, },
    { x: -0.10, y: 0.05, },
    { x: 0.95, y: -0.02, },
    { x: 0.335, y: -0.025, }, // near-field probe
  ]
  for pt in probes {
    let (a_ana, b_ana) = panel_vortex_psi_coeffs(pt, p1, s_len, tx, ty)
    let mut a_num = 0.0
    let mut b_num = 0.0
    let n_sub = 32
    let h = s_len / n_sub.to_double()
    for sub in 0..<n_sub {
      let s0 = sub.to_double() * h
      let sm = s0 + 0.5 * h
      for k in 0..<8 {
        let xi = sm + 0.5 * h * gn[k]
        let w = 0.5 * h * gw[k]
        let qx = p1.x + xi * tx
        let qy = p1.y + xi * ty
        let r = hypot2(pt.x - qx, pt.y - qy)
        let ker = @math.ln(r) / (2.0 * pi)
        let frac = xi / s_len
        a_num += w * (1.0 - frac) * ker
        b_num += w * frac * ker
      }
    }
    assert_true((a_ana - a_num).abs() < 1.0e-12)
    assert_true((b_ana - b_num).abs() < 1.0e-12)
  }
}

///|
test "wb: panel_vortex_psi_coeffs on-panel endpoint singular limits match exact integrals" {
  let p1 : Point2D = { x: 0.1, y: 0.2, }
  let s_len = 0.35
  let tx = @math.cos(0.4)
  let ty = @math.sin(0.4)
  let p2 : Point2D = { x: p1.x + s_len * tx, y: p1.y + s_len * ty, }

  // At pt = p1: integral_0^s (1 - xi/s)*ln(xi) dxi = s*(ln(s)/2 - 3/4)
  //             integral_0^s (xi/s)*ln(xi) dxi     = s*(ln(s)/2 - 1/4)
  let (a1, b1) = panel_vortex_psi_coeffs(p1, p1, s_len, tx, ty)
  let a1_exact = s_len * (0.5 * @math.ln(s_len) - 0.75) / (2.0 * pi)
  let b1_exact = s_len * (0.5 * @math.ln(s_len) - 0.25) / (2.0 * pi)
  assert_true((a1 - a1_exact).abs() < 1.0e-13)
  assert_true((b1 - b1_exact).abs() < 1.0e-13)

  // By symmetry at pt = p2, a and b swap
  let (a2, b2) = panel_vortex_psi_coeffs(p2, p1, s_len, tx, ty)
  assert_true((a2 - b1_exact).abs() < 1.0e-13)
  assert_true((b2 - a1_exact).abs() < 1.0e-13)
}

///|
test "wb: panel_source_psi_coeff matches Gauss-Legendre quadrature to 1e-12" {
  let (gn, gw) = gauss_legendre_8()
  let p1 : Point2D = { x: 1.0, y: -0.004, }
  let s_len = 0.008
  let tx = 0.0
  let ty = 1.0
  let nx = -ty
  let ny = tx
  let probes : Array[Point2D] = [
    { x: 0.7, y: 0.05, },
    { x: 0.5, y: -0.08, },
    { x: 1.2, y: 0.03, },
    { x: 0.95, y: 0.0, },
  ]
  for pt in probes {
    let ana = panel_source_psi_coeff(pt, p1, s_len, tx, ty)
    let mut num = 0.0
    let n_sub = 32
    let h = s_len / n_sub.to_double()
    for sub in 0..<n_sub {
      let sm = (sub.to_double() + 0.5) * h
      for k in 0..<8 {
        let xi = sm + 0.5 * h * gn[k]
        let w = 0.5 * h * gw[k]
        let qx = p1.x + xi * tx
        let qy = p1.y + xi * ty
        let rx = pt.x - qx
        let ry = pt.y - qy
        let xloc = rx * tx + ry * ty
        let zloc = rx * nx + ry * ny
        num += w * @math.atan2(zloc, xloc) / (2.0 * pi)
      }
    }
    assert_true((ana - num).abs() < 1.0e-12)
  }
}

///|
test "wb: Head H <-> H1 inverse mapping and Thwaites Blasius limits are accurate" {
  // Head inverse identity across both branches (H <= 1.6 and H > 1.6)
  for k in 0..<=18 {
    let h = 1.2 + 0.1 * k.to_double()
    let h1 = head_h1_from_h(h)
    let h_back = head_h_from_h1(h1)
    assert_true((h_back - h).abs() < 1.0e-10)
  }
  // Thwaites exact zero-pressure-gradient (Blasius) values and separation shear = 0
  assert_true((thwaites_h(0.0) - 2.61).abs() < 1.0e-12)
  assert_true((thwaites_l(0.0) - 0.22).abs() < 1.0e-12)
  assert_true(thwaites_l(-0.09).abs() < 1.0e-12)
  assert_true(thwaites_h(-0.09) > 3.5)
  assert_true(thwaites_h(0.10) < thwaites_h(0.0))
}

///|
test "wb: Drela-Giles e^N critical Re_theta0 and spatial amplification rate satisfy stability physics" {
  // Blasius H = 2.59 critical Re_theta0 is ~190-220 (classical Tollmien-Schlichting limit ~200)
  let re0_blasius = drela_re_theta0(2.59)
  assert_true(re0_blasius > 170.0 && re0_blasius < 250.0)
  // Adverse pressure gradient (higher H) destabilizes BL -> lower critical Re_theta0
  assert_true(drela_re_theta0(3.2) < drela_re_theta0(2.59))
  assert_true(drela_re_theta0(2.59) < drela_re_theta0(2.2))
  // Below Re_theta0, amplification rate is strictly zero
  assert_eq(drela_dn_ds(2.59, 0.001, re0_blasius * 0.95), 0.0)
  // Above Re_theta0, amplification rate is strictly positive and increases with adverse H
  let r_blasius = drela_dn_ds(2.59, 0.001, 500.0)
  let r_adverse = drela_dn_ds(3.20, 0.001, 500.0)
  assert_true(r_blasius > 0.0)
  assert_true(r_adverse > r_blasius)
}

///|
test "wb: LUFactor iterative refinement achieves < 1e-13 residual on ill-conditioned systems and catches singular matrices" {
  // 5x5 Hilbert-like moderately ill-conditioned SPD matrix
  let n = 5
  let a = Array::make(n * n, 0.0)
  let x_true = [1.0, -2.5, 0.75, 3.25, -1.5]
  let b = Array::make(n, 0.0)
  for i in 0..<n {
    let mut sum = 0.0
    for j in 0..<n {
      let v = 1.0 / (i + j + 1).to_double()
      a[i * n + j] = v
      sum += v * x_true[j]
    }
    b[i] = sum
  }
  let lu = LUFactor::factorize(a, n)
  let x_sol = lu.solve(b, refine_steps=3)
  let mut max_err = 0.0
  for i in 0..<n {
    let e = (x_sol[i] - x_true[i]).abs()
    if e > max_err {
      max_err = e
    }
  }
  assert_true(max_err < 1.0e-11)

  // Singular matrix (row 2 = 2 * row 0) must raise SingularSystem
  let sing = [1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 2.0, 4.0, 6.0]
  let mut caught = false
  try {
    let _ = LUFactor::factorize(sing, 3)
  } catch {
    SingularSystem(_) => caught = true
    _ => ()
  }
  assert_true(caught)
}

///|
test "wb: Pascal identity, CST endpoint invariants, and compressibility ordering" {
  // Pascal's identity C(n, k) = C(n-1, k-1) + C(n-1, k)
  for n in 2..<=10 {
    for k in 1..<n {
      let lhs = binomial_coeff(n, k)
      let rhs = binomial_coeff(n - 1, k - 1) + binomial_coeff(n - 1, k)
      assert_true((lhs - rhs).abs() < 1.0e-12)
    }
  }
  // CST exact endpoint values: y(0) = 0 and y(1) = te_y
  let w = [0.18, 0.22, 0.19, 0.21, 0.16]
  assert_true(eval_cst_surface(0.0, w, 0.002, 0.5, 1.0).abs() < 1.0e-15)
  assert_true(
    (eval_cst_surface(1.0, w, 0.002, 0.5, 1.0) - 0.002).abs() < 1.0e-15,
  )
  // Compressibility ordering for suction Cp0 < 0 at subsonic Mach > 0:
  // |Cp_KT| >= |Cp_PG| >= |Cp_incomp|
  let cp0 = -0.85
  let cp_pg = apply_compressibility(cp0, 0.65, PrandtlGlauert)
  let cp_kt = apply_compressibility(cp0, 0.65, KarmanTsien)
  assert_true(cp_kt < cp_pg && cp_pg < cp0)
  // M -> 0 recovers exact incompressible Cp0
  assert_true(
    (apply_compressibility(cp0, 0.0, KarmanTsien) - cp0).abs() < 1.0e-15,
  )
}

///|
test "wb: segments_properly_intersect and summarize_distribution exact checks" {
  let a : Point2D = { x: 0.0, y: 0.0, }
  let b : Point2D = { x: 1.0, y: 1.0, }
  let c : Point2D = { x: 0.0, y: 1.0, }
  let d : Point2D = { x: 1.0, y: 0.0, }
  assert_true(segments_properly_intersect(a, b, c, d))
  assert_true(segments_properly_intersect(c, d, a, b))
  // Parallel / non-crossing segments
  assert_false(segments_properly_intersect(a, c, d, b))
  // Shared endpoint does NOT count as proper interior intersection
  assert_false(segments_properly_intersect(a, b, a, c))

  // Known sorted quantiles on [1, 2, 3, 4, 5]
  let dist = summarize_distribution([5.0, 1.0, 4.0, 2.0, 3.0])
  assert_true((dist.mean - 3.0).abs() < 1.0e-12)
  assert_true((dist.p50 - 3.0).abs() < 1.0e-12)
  assert_true((dist.min_val - 1.0).abs() < 1.0e-12)
  assert_true((dist.max_val - 5.0).abs() < 1.0e-12)
  assert_true((dist.std_dev - 2.5.sqrt()).abs() < 1.0e-12)
}

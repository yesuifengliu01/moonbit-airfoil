///|
/// Kulfan (2008) Class-Shape Transformation (CST) parametric airfoil representation.
///
/// Surface equations:
/// - `C(x) = x^n1 * (1 - x)^n2` (default `n1 = 0.5`, `n2 = 1.0` for round LE + sharp/wedge TE)
/// - `y_u(x) = C(x) * sum_i A_u[i] * B_{i,n}(x) + x * te_upper_y`
/// - `y_l(x) = C(x) * sum_i A_l[i] * B_{i,n}(x) + x * te_lower_y`
/// Signed `lower_weights` allow arbitrary camber, aft-loaded cusps, and reflex airfoils.
#derive(Debug, ToJson)
pub(all) struct CstAirfoil {
  name : String
  upper_weights : Array[Double]
  lower_weights : Array[Double]
  te_upper_y : Double
  te_lower_y : Double
  n1 : Double
  n2 : Double
}

///|
/// Result of fitting a Kulfan CST parameterization to an arbitrary airfoil contour.
#derive(Debug, ToJson)
pub(all) struct CstFitResult {
  cst : CstAirfoil
  order : Int32
  rms_error : Double
  max_error : Double
  upper_rms : Double
  lower_rms : Double
  leading_edge_radius_est : Double
}

///|
/// Result of Levenberg-Marquardt Damped Least-Squares (DLS) inverse Cp airfoil design.
#derive(Debug, ToJson)
pub(all) struct InverseCpResult {
  initial_cst : CstAirfoil
  optimized_cst : CstAirfoil
  optimized_airfoil : Airfoil
  initial_rms_cp : Double
  final_rms_cp : Double
  reduction_ratio : Double
  iterations : Int32
  converged : Bool
  final_aero : AeroResult
  history_rms : Array[Double]
}

///|
/// Result of constrained Levenberg-Marquardt DLS aerodynamic L/D & drag optimization.
#derive(Debug, ToJson)
pub(all) struct AirfoilOptResult {
  initial_cst : CstAirfoil
  optimized_cst : CstAirfoil
  optimized_airfoil : Airfoil
  initial_cl : Double
  final_cl : Double
  initial_cd : Double
  final_cd : Double
  initial_ld : Double
  final_ld : Double
  initial_thickness : Double
  final_thickness : Double
  initial_cm : Double
  final_cm : Double
  iterations : Int32
  converged : Bool
  audit_passed : Bool
  history_ld : Array[Double]
}

///|
/// Exact binomial coefficient `C(n, k)` computed in double precision.
fn binomial_coeff(n : Int32, k : Int32) -> Double {
  if k < 0 || k > n {
    return 0.0
  }
  let m = if k > n - k { n - k } else { k }
  let mut res = 1.0
  for i in 1..<=m {
    res = res * (n - m + i).to_double() / i.to_double()
  }
  res
}

///|
/// Bernstein basis polynomial `B_{i,n}(x) = C(n, i) * x^i * (1 - x)^(n - i)`.
pub fn bernstein_basis(i : Int32, n : Int32, x : Double) -> Double {
  if i < 0 || i > n {
    return 0.0
  }
  let xc = clamp_double(x, 0.0, 1.0)
  let c = binomial_coeff(n, i)
  let p1 = if i == 0 { 1.0 } else { @math.pow(xc, i.to_double()) }
  let p2 = if i == n { 1.0 } else { @math.pow(1.0 - xc, (n - i).to_double()) }
  c * p1 * p2
}

///|
/// Kulfan class function `C(x) = x^n1 * (1 - x)^n2`.
pub fn cst_class_function(
  x : Double,
  n1~ : Double = 0.5,
  n2~ : Double = 1.0,
) -> Double {
  let xc = clamp_double(x, 0.0, 1.0)
  if xc <= 0.0 || xc >= 1.0 {
    return 0.0
  }
  @math.pow(xc, n1) * @math.pow(1.0 - xc, n2)
}

///|
/// Evaluate a CST surface coordinate `y(x)` for a given weight array and trailing-edge offset.
fn eval_cst_surface(
  x : Double,
  weights : Array[Double],
  te_y : Double,
  n1 : Double,
  n2 : Double,
) -> Double {
  let n = weights.length() - 1
  if n < 0 {
    return x * te_y
  }
  let c_val = cst_class_function(x, n1~, n2~)
  let mut s_val = 0.0
  for i in 0..<=n {
    s_val += weights[i] * bernstein_basis(i, n, x)
  }
  c_val * s_val + x * te_y
}

///|
/// Construct a CST airfoil with default class exponents `(N1 = 0.5, N2 = 1.0)`.
pub fn CstAirfoil::new(
  name : String,
  upper_weights : Array[Double],
  lower_weights : Array[Double],
  te_upper_y~ : Double = 0.0,
  te_lower_y~ : Double = 0.0,
  n1~ : Double = 0.5,
  n2~ : Double = 1.0,
) -> CstAirfoil raise AirfoilError {
  if upper_weights.is_empty() || lower_weights.is_empty() {
    raise InvalidParameter(
      "CST upper and lower weight arrays must be non-empty",
    )
  }
  if !is_finite(n1) || !is_finite(n2) || n1 <= 0.0 || n2 <= 0.0 {
    raise InvalidParameter(
      "CST class exponents n1, n2 must be positive finite numbers",
    )
  }
  if !is_finite(te_upper_y) || !is_finite(te_lower_y) || te_upper_y < te_lower_y {
    raise InvalidParameter(
      "CST trailing-edge offsets must be finite with te_upper_y >= te_lower_y",
    )
  }
  for w in upper_weights {
    if !is_finite(w) {
      raise InvalidParameter("non-finite CST upper weight")
    }
  }
  for w in lower_weights {
    if !is_finite(w) {
      raise InvalidParameter("non-finite CST lower weight")
    }
  }
  { name, upper_weights, lower_weights, te_upper_y, te_lower_y, n1, n2, }
}

///|
/// Built-in transonic / supercritical-inspired CST airfoil preset (flat-top upper suction
/// profile with modest aft-loaded cusp, ~11.5% thickness).
pub fn CstAirfoil::supercritical_preset() -> CstAirfoil {
  {
    name: "CST-Supercritical-115",
    upper_weights: [0.165, 0.215, 0.195, 0.210, 0.185, 0.215],
    lower_weights: [-0.155, -0.150, -0.175, -0.075, -0.005, 0.065],
    te_upper_y: 0.001,
    te_lower_y: -0.001,
    n1: 0.5,
    n2: 1.0,
  }
}

///|
/// Sample a `CstAirfoil` into a cosine-clustered counter-clockwise `Airfoil` contour.
pub fn CstAirfoil::to_airfoil(
  self : CstAirfoil,
  n_panels~ : Int32 = 120,
) -> Airfoil raise AirfoilError {
  if n_panels < 20 || n_panels > 600 {
    raise InvalidParameter("CST n_panels must be in [20, 600]")
  }
  let half = n_panels / 2
  let pts : Array[Point2D] = []
  // Upper surface: TE (x=1) -> LE (x=0)
  for i in 0..<=half {
    let beta = pi * (half - i).to_double() / half.to_double()
    let x = 0.5 * (1.0 - @math.cos(beta))
    let y = if i == half {
      0.0
    } else {
      eval_cst_surface(x, self.upper_weights, self.te_upper_y, self.n1, self.n2)
    }
    pts.push({ x, y, })
  }
  // Lower surface: LE (skip duplicate 0) -> TE (x=1)
  for i in 1..<=half {
    let beta = pi * i.to_double() / half.to_double()
    let x = 0.5 * (1.0 - @math.cos(beta))
    let y = eval_cst_surface(
      x,
      self.lower_weights,
      self.te_lower_y,
      self.n1,
      self.n2,
    )
    pts.push({ x, y, })
  }
  // Verify positive interior thickness (no crossover)
  for i in 1..<half {
    let beta = pi * i.to_double() / half.to_double()
    let x = 0.5 * (1.0 - @math.cos(beta))
    let yu = eval_cst_surface(
      x,
      self.upper_weights,
      self.te_upper_y,
      self.n1,
      self.n2,
    )
    let yl = eval_cst_surface(
      x,
      self.lower_weights,
      self.te_lower_y,
      self.n1,
      self.n2,
    )
    if yu <= yl + 1.0e-6 {
      raise GeometryError(
        "CST upper/lower surface crossover detected near x=" + x.to_string(),
      )
    }
  }
  { name: self.name, points: pts, }
}

///|
/// Fit one CST surface's Bernstein weights of degree `order` to `(x, y)` points
/// via exact regularized normal equations `(M^T M + reg*I) w = M^T b`.
fn fit_cst_surface_weights(
  pts : Array[Point2D],
  order : Int32,
  te_y : Double,
  n1 : Double,
  n2 : Double,
) -> (Array[Double], Double, Double) raise AirfoilError {
  let k = order + 1
  let ata = Array::make(k * k, 0.0)
  let atb = Array::make(k, 0.0)
  for p in pts {
    let x = clamp_double(p.x, 0.0, 1.0)
    if x <= 1.0e-7 || x >= 1.0 - 1.0e-7 {
      continue
    }
    let c_val = cst_class_function(x, n1~, n2~)
    let row = Array::makei(k, j => c_val * bernstein_basis(j, order, x))
    let rhs_val = p.y - x * te_y
    for r in 0..<k {
      atb[r] = atb[r] + row[r] * rhs_val
      for c in 0..<k {
        ata[r * k + c] = ata[r * k + c] + row[r] * row[c]
      }
    }
  }
  for r in 0..<k {
    ata[r * k + r] = ata[r * k + r] + 1.0e-12
  }
  let lu = LUFactor::factorize(ata, k)
  let w = lu.solve(atb, refine_steps=2)

  let mut sum_sq = 0.0
  let mut max_err = 0.0
  let mut count = 0
  for p in pts {
    let x = clamp_double(p.x, 0.0, 1.0)
    let pred = eval_cst_surface(x, w, te_y, n1, n2)
    let e = (pred - p.y).abs()
    sum_sq += e * e
    if e > max_err {
      max_err = e
    }
    count += 1
  }
  let rms = if count > 0 { (sum_sq / count.to_double()).sqrt() } else { 0.0 }
  (w, rms, max_err)
}

///|
/// Fit a Kulfan CST parameterization of Bernstein degree `order` (default `6`, i.e. 7 weights
/// per surface) to an arbitrary airfoil contour using exact linear least squares.
pub fn fit_cst(
  airfoil : Airfoil,
  order~ : Int32 = 6,
  n1~ : Double = 0.5,
  n2~ : Double = 1.0,
) -> CstFitResult raise AirfoilError {
  if order < 2 || order > 12 {
    raise InvalidParameter("CST Bernstein order must be in [2, 12]")
  }
  if !is_finite(n1) || !is_finite(n2) || n1 <= 0.0 || n2 <= 0.0 {
    raise InvalidParameter("CST class exponents n1, n2 must be positive")
  }
  // Preserve pitch datum when already chord-aligned on [0, 1] (only shifting/scaling x
  // linearly onto [0, 1] so curved-nose cambered NACA points with x slightly < 0 map cleanly).
  let mut min_x = 1.0e30
  let mut max_x = -1.0e30
  for p in airfoil.points {
    if p.x < min_x {
      min_x = p.x
    }
    if p.x > max_x {
      max_x = p.x
    }
  }
  let span_x = max_x - min_x
  let aligned : Airfoil = if min_x >= -0.05 &&
    max_x <= 1.05 &&
    (span_x - 1.0).abs() < 0.05 {
    // Pure translation + uniform scaling putting min-x nose at (0, 0) without rotating pitch datum
    let mut le_idx = 0
    for i in 1..<airfoil.points.length() {
      if airfoil.points[i].x < airfoil.points[le_idx].x {
        le_idx = i
      }
    }
    let le_pt = airfoil.points[le_idx]
    let mapped = Array::makei(airfoil.points.length(), i => {
      let p = airfoil.points[i]
      { x: (p.x - le_pt.x) / span_x, y: (p.y - le_pt.y) / span_x, }
    })
    { name: airfoil.name, points: mapped, }
  } else {
    airfoil.normalize_chord()
  }
  let mut le_split = 0
  for i in 1..<aligned.points.length() {
    if aligned.points[i].x < aligned.points[le_split].x {
      le_split = i
    }
  }
  let upper : Array[Point2D] = []
  let mut idx_u = le_split
  while idx_u >= 0 {
    upper.push(aligned.points[idx_u])
    idx_u -= 1
  }
  let lower : Array[Point2D] = []
  for idx_l in le_split..<aligned.points.length() {
    lower.push(aligned.points[idx_l])
  }
  let te_u = upper[upper.length() - 1].y
  let te_l = lower[lower.length() - 1].y
  let (uw, u_rms, u_max) = fit_cst_surface_weights(upper, order, te_u, n1, n2)
  let (lw, l_rms, l_max) = fit_cst_surface_weights(lower, order, te_l, n1, n2)
  let rms_all = (0.5 * (u_rms * u_rms + l_rms * l_rms)).sqrt()
  let max_all = max_double(u_max, l_max)
  // Kulfan leading-edge radius theorem (for N1 = 0.5): R_LE = 0.5 * ((A_u0 - A_l0) / 2)^2
  let a0_half = 0.5 * (uw[0] - lw[0])
  let r_le = 0.5 * a0_half * a0_half
  let cst : CstAirfoil = {
    name: airfoil.name + "-CST" + order.to_string(),
    upper_weights: uw,
    lower_weights: lw,
    te_upper_y: te_u,
    te_lower_y: te_l,
    n1,
    n2,
  }
  {
    cst,
    order,
    rms_error: rms_all,
    max_error: max_all,
    upper_rms: u_rms,
    lower_rms: l_rms,
    leading_edge_radius_est: r_le,
  }
}

///|
/// Sample surface `Cp(x)` along the upper or lower branch of an `AeroResult`.
fn sample_surface_cp(
  result : AeroResult,
  upper : Bool,
  x_queries : Array[Double],
) -> Array[Double] {
  let pts : Array[Point2D] = Array::makei(result.nodes.length(), i => {
    x: result.nodes[i].x,
    y: result.nodes[i].y,
  })
  let le = leading_edge_index(pts)
  let xs : Array[Double] = []
  let cps : Array[Double] = []
  if upper {
    let mut i = le
    while i >= 0 {
      xs.push(result.nodes[i].x)
      cps.push(result.nodes[i].cp)
      i -= 1
    }
  } else {
    for i in le..<result.nodes.length() {
      xs.push(result.nodes[i].x)
      cps.push(result.nodes[i].cp)
    }
  }
  let n = xs.length()
  let out : Array[Double] = []
  for xq in x_queries {
    if xq <= xs[0] {
      out.push(cps[0])
    } else if xq >= xs[n - 1] {
      out.push(cps[n - 1])
    } else {
      let mut found = cps[n - 1]
      for k in 0..<(n - 1) {
        if xq >= xs[k] && xq <= xs[k + 1] {
          let dx = xs[k + 1] - xs[k]
          let t = if dx.abs() <= 1.0e-14 { 0.5 } else { (xq - xs[k]) / dx }
          found = cps[k] + t * (cps[k + 1] - cps[k])
          break
        }
      }
      out.push(found)
    }
  }
  out
}

///|
/// Solve one column-equilibrated Levenberg-Marquardt DLS step:
/// `(J^T J + lambda * diag(J^T J) + eps * I) * delta = -J^T r`.
fn solve_lm_step(
  jac : Array[Double],
  res : Array[Double],
  n_res : Int32,
  n_vars : Int32,
  lambda : Double,
  max_step : Double,
) -> Array[Double] raise AirfoilError {
  let jtj = Array::make(n_vars * n_vars, 0.0)
  let jtr = Array::make(n_vars, 0.0)
  for c in 0..<n_vars {
    let mut g = 0.0
    for r in 0..<n_res {
      g += jac[r * n_vars + c] * res[r]
    }
    jtr[c] = -g
    for c2 in c..<n_vars {
      let mut s = 0.0
      for r in 0..<n_res {
        s += jac[r * n_vars + c] * jac[r * n_vars + c2]
      }
      jtj[c * n_vars + c2] = s
      jtj[c2 * n_vars + c] = s
    }
  }
  for c in 0..<n_vars {
    let d = jtj[c * n_vars + c]
    let damp = lambda * max_double(d, 1.0e-4) + 1.0e-9
    jtj[c * n_vars + c] = d + damp
  }
  let lu = LUFactor::factorize(jtj, n_vars)
  let step = lu.solve(jtr, refine_steps=1)
  // Trust-region max-component clip to protect airfoil geometry integrity
  let mut max_abs = 0.0
  for v in step {
    if v.abs() > max_abs {
      max_abs = v.abs()
    }
  }
  if max_abs > max_step && max_abs > 1.0e-12 {
    let s = max_step / max_abs
    for i in 0..<n_vars {
      step[i] = step[i] * s
    }
  }
  step
}

///|
fn cst_from_vec(base : CstAirfoil, vec : Array[Double]) -> CstAirfoil {
  let nu = base.upper_weights.length()
  let nl = base.lower_weights.length()
  let uw = Array::makei(nu, i => vec[i])
  let lw = Array::makei(nl, i => vec[nu + i])
  { ..base, upper_weights: uw, lower_weights: lw, }
}

///|
fn cst_to_vec(cst : CstAirfoil) -> Array[Double] {
  let out : Array[Double] = []
  for w in cst.upper_weights {
    out.push(w)
  }
  for w in cst.lower_weights {
    out.push(w)
  }
  out
}

///|
/// Levenberg-Marquardt Damped Least-Squares (DLS) Inverse `Cp` Airfoil Designer.
///
/// Starting from `initial_cst`, optimizes CST Bernstein weights so the airfoil's
/// surface pressure distribution matches `target_airfoil`'s `Cp(x)` at `conditions`.
/// Enforces geometric validity and thickness positivity at every accepted step.
pub fn optimize_inverse_cp(
  initial_cst : CstAirfoil,
  target_airfoil : Airfoil,
  conditions : FlowConditions,
  max_iter~ : Int32 = 12,
  n_panels~ : Int32 = 72,
  tol_rms~ : Double = 5.0e-3,
) -> InverseCpResult raise AirfoilError {
  conditions.validate()
  if max_iter < 1 || max_iter > 60 {
    raise InvalidParameter("max_iter must be in [1, 60]")
  }
  // Use inviscid flow for target Cp extraction unless user explicitly requested viscous
  let target_aero = analyze(target_airfoil, conditions)
  // Sample 18 interior chord stations clustered toward the leading edge
  let n_samp = 18
  let x_samp = Array::makei(n_samp, k => {
    let t = (k + 1).to_double() / (n_samp + 1).to_double()
    0.03 + 0.92 * 0.5 * (1.0 - @math.cos(pi * t))
  })
  let target_cp_u = sample_surface_cp(target_aero, true, x_samp)
  let target_cp_l = sample_surface_cp(target_aero, false, x_samp)

  let nu = initial_cst.upper_weights.length()
  let nl = initial_cst.lower_weights.length()
  let n_vars = nu + nl
  let n_smooth = (if nu >= 3 { nu - 2 } else { 0 }) +
    (if nl >= 3 { nl - 2 } else { 0 })
  let n_res = 2 * n_samp + n_smooth

  fn eval_res(
    vec : Array[Double],
  ) -> (Array[Double], Double, AeroResult, Airfoil) raise AirfoilError {
    let cst_cur = cst_from_vec(initial_cst, vec)
    let foil = cst_cur.to_airfoil(n_panels~)
    let aero = analyze(foil, conditions)
    let cp_u = sample_surface_cp(aero, true, x_samp)
    let cp_l = sample_surface_cp(aero, false, x_samp)
    let r : Array[Double] = []
    let mut sum_cp_sq = 0.0
    for k in 0..<n_samp {
      let du = cp_u[k] - target_cp_u[k]
      r.push(du)
      sum_cp_sq += du * du
    }
    for k in 0..<n_samp {
      let dl = cp_l[k] - target_cp_l[k]
      r.push(dl)
      sum_cp_sq += dl * dl
    }
    // Mild second-difference smoothness regularization
    let w_reg = 0.04
    for i in 1..<(nu - 1) {
      r.push(w_reg * (vec[i - 1] - 2.0 * vec[i] + vec[i + 1]))
    }
    for i in 1..<(nl - 1) {
      let idx = nu + i
      r.push(w_reg * (vec[idx - 1] - 2.0 * vec[idx] + vec[idx + 1]))
    }
    let cp_rms = (sum_cp_sq / (2 * n_samp).to_double()).sqrt()
    (r, cp_rms, aero, foil)
  }

  fn norm_sq(arr : Array[Double]) -> Double {
    let mut s = 0.0
    for v in arr {
      s += v * v
    }
    s
  }

  let mut cur_vec = cst_to_vec(initial_cst)
  let (init_r, init_rms, init_aero, init_foil) = eval_res(cur_vec)
  let mut cur_r = init_r
  let mut cur_cost = norm_sq(cur_r)
  let mut cur_rms = init_rms
  let mut cur_aero = init_aero
  let mut cur_foil = init_foil
  let history : Array[Double] = [init_rms]
  let mut lambda = 1.0e-2
  let mut iters = 0
  let mut converged = init_rms <= tol_rms
  let fd_h = 8.0e-4

  for iter in 1..<=max_iter {
    if converged {
      break
    }
    iters = iter
    // Build forward finite-difference Jacobian
    let jac = Array::make(n_res * n_vars, 0.0)
    for c in 0..<n_vars {
      let pert = cur_vec.copy()
      pert[c] = pert[c] + fd_h
      let r_p = try {
        let (rp, _, _, _) = eval_res(pert)
        rp
      } catch {
        _ => cur_r
      }
      for row in 0..<n_res {
        jac[row * n_vars + c] = (r_p[row] - cur_r[row]) / fd_h
      }
    }

    let mut accepted = false
    for _ in 0..<6 {
      let step = solve_lm_step(jac, cur_r, n_res, n_vars, lambda, 0.06)
      let cand = Array::makei(n_vars, i => cur_vec[i] + step[i])
      let trial = Some(eval_res(cand)) catch { _ => None }
      if trial is Some((cand_r, cand_rms, cand_aero, cand_foil)) {
        let cand_cost = norm_sq(cand_r)
        if cand_cost < cur_cost {
          cur_vec = cand
          cur_r = cand_r
          cur_cost = cand_cost
          cur_rms = cand_rms
          cur_aero = cand_aero
          cur_foil = cand_foil
          lambda = max_double(lambda * 0.4, 1.0e-5)
          accepted = true
          break
        }
      }
      lambda = min_double(lambda * 4.0, 1.0e4)
    }
    history.push(cur_rms)
    if cur_rms <= tol_rms {
      converged = true
      break
    }
    if !accepted {
      break
    }
  }

  let opt_cst = {
    ..cst_from_vec(initial_cst, cur_vec),
    name: initial_cst.name + "-InverseCp",
  }
  let opt_foil : Airfoil = { ..cur_foil, name: opt_cst.name, }
  let ratio = if cur_rms > 1.0e-12 { init_rms / cur_rms } else { 1.0e6 }
  {
    initial_cst,
    optimized_cst: opt_cst,
    optimized_airfoil: opt_foil,
    initial_rms_cp: init_rms,
    final_rms_cp: cur_rms,
    reduction_ratio: ratio,
    iterations: iters,
    converged,
    final_aero: cur_aero,
    history_rms: history,
  }
}

///|
/// Constrained Levenberg-Marquardt DLS Airfoil Optimizer for Cruise Efficiency (`L/D`)
/// and Drag Minimization at Fixed or Free Lift Coefficient.
///
/// Optimizes CST Bernstein weights to minimize profile drag / maximize `L/D` under
/// viscous flow while enforcing:
/// - minimum structural thickness `t/c >= min_thickness`,
/// - pitching-moment envelope `|Cm_c/4| <= max_abs_cm`,
/// - optional cruise lift target `target_cl`,
/// - geometry non-crossing and smoothness regularity.
pub fn optimize_airfoil_ld(
  initial_cst : CstAirfoil,
  conditions : FlowConditions,
  min_thickness~ : Double = 0.10,
  max_abs_cm~ : Double = 0.15,
  target_cl~ : Double? = None,
  max_iter~ : Int32 = 10,
  n_panels~ : Int32 = 72,
) -> AirfoilOptResult raise AirfoilError {
  conditions.validate()
  if !conditions.viscous {
    raise InvalidParameter(
      "optimize_airfoil_ld requires viscous FlowConditions",
    )
  }
  if max_iter < 1 || max_iter > 40 {
    raise InvalidParameter("max_iter must be in [1, 40]")
  }
  if !is_finite(min_thickness) || min_thickness <= 0.02 || min_thickness >= 0.35 {
    raise InvalidParameter("min_thickness must be in (0.02, 0.35)")
  }
  let nu = initial_cst.upper_weights.length()
  let nl = initial_cst.lower_weights.length()
  let n_vars = nu + nl
  let n_smooth = (if nu >= 3 { nu - 2 } else { 0 }) +
    (if nl >= 3 { nl - 2 } else { 0 })
  // Residuals: [drag/LD objective, lift target, thickness floor, Cm bound, smoothness...]
  let n_res = 4 + n_smooth

  fn eval_obj(
    vec : Array[Double],
  ) -> (Array[Double], AeroResult, AirfoilMetrics, Airfoil, Double) raise AirfoilError {
    let cst_cur = cst_from_vec(initial_cst, vec)
    let foil = cst_cur.to_airfoil(n_panels~)
    let metrics = foil.metrics()
    let aero = analyze(foil, conditions)
    if !aero.converged || !is_finite(aero.cd) || aero.cd <= 1.0e-5 {
      raise ConvergenceError(
        "viscous solve did not converge at trial CST geometry",
      )
    }
    let ld = aero.cl / aero.cd
    let r : Array[Double] = []
    match target_cl {
      Some(cl_t) => {
        // Minimize Cd strongly while tracking target_cl accurately
        r.push(120.0 * aero.cd)
        r.push(10.0 * (aero.cl - cl_t))
      }
      None => {
        // Maximize L/D directly by minimizing 100 / max(L/D, 1) and Cd
        r.push(100.0 / max_double(ld, 1.0))
        r.push(40.0 * aero.cd)
      }
    }
    // Structural thickness inequality penalty
    let t_viol = max_double(0.0, min_thickness - metrics.max_thickness)
    r.push(80.0 * t_viol)
    // Pitching moment magnitude envelope penalty
    let cm_viol = max_double(0.0, aero.cm_quarter_chord.abs() - max_abs_cm)
    r.push(40.0 * cm_viol)
    // Smoothness regularization on CST weight curvature
    let w_reg = 0.25
    for i in 1..<(nu - 1) {
      r.push(w_reg * (vec[i - 1] - 2.0 * vec[i] + vec[i + 1]))
    }
    for i in 1..<(nl - 1) {
      let idx = nu + i
      r.push(w_reg * (vec[idx - 1] - 2.0 * vec[idx] + vec[idx + 1]))
    }
    (r, aero, metrics, foil, ld)
  }

  fn cost_of(r : Array[Double]) -> Double {
    let mut s = 0.0
    for v in r {
      s += v * v
    }
    s
  }

  let mut cur_vec = cst_to_vec(initial_cst)
  let (r0, aero0, met0, foil0, ld0) = eval_obj(cur_vec)
  let mut cur_r = r0
  let mut cur_cost = cost_of(cur_r)
  let mut cur_aero = aero0
  let mut cur_met = met0
  let mut cur_foil = foil0
  let mut cur_ld = ld0
  let history_ld : Array[Double] = [ld0]
  let mut lambda = 5.0e-2
  let mut iters = 0
  let mut converged = false
  let fd_h = 2.0e-3

  for iter in 1..<=max_iter {
    iters = iter
    let jac = Array::make(n_res * n_vars, 0.0)
    for c in 0..<n_vars {
      let pert = cur_vec.copy()
      pert[c] = pert[c] + fd_h
      let r_p = try {
        let (rp, _, _, _, _) = eval_obj(pert)
        rp
      } catch {
        _ => cur_r
      }
      for row in 0..<n_res {
        jac[row * n_vars + c] = (r_p[row] - cur_r[row]) / fd_h
      }
    }

    let mut accepted = false
    for _ in 0..<6 {
      let step = solve_lm_step(jac, cur_r, n_res, n_vars, lambda, 0.035)
      let cand = Array::makei(n_vars, i => cur_vec[i] + step[i])
      let trial = Some(eval_obj(cand)) catch { _ => None }
      if trial is Some((cr, ca, cm, cf, cld)) {
        let c_cost = cost_of(cr)
        if c_cost < cur_cost - 1.0e-6 {
          let rel_improv = (cur_cost - c_cost) / max_double(cur_cost, 1.0e-9)
          cur_vec = cand
          cur_r = cr
          cur_cost = c_cost
          cur_aero = ca
          cur_met = cm
          cur_foil = cf
          cur_ld = cld
          lambda = max_double(lambda * 0.45, 1.0e-4)
          accepted = true
          if rel_improv < 1.0e-4 {
            converged = true
          }
          break
        }
      }
      lambda = min_double(lambda * 3.5, 1.0e4)
    }
    history_ld.push(cur_ld)
    if converged || !accepted {
      converged = true
      break
    }
  }

  let opt_cst = {
    ..cst_from_vec(initial_cst, cur_vec),
    name: initial_cst.name + "-OptLD",
  }
  let opt_foil : Airfoil = { ..cur_foil, name: opt_cst.name, }
  let cert = audit_aero_result(opt_foil, cur_aero)
  {
    initial_cst,
    optimized_cst: opt_cst,
    optimized_airfoil: opt_foil,
    initial_cl: aero0.cl,
    final_cl: cur_aero.cl,
    initial_cd: aero0.cd,
    final_cd: cur_aero.cd,
    initial_ld: ld0,
    final_ld: cur_ld,
    initial_thickness: met0.max_thickness,
    final_thickness: cur_met.max_thickness,
    initial_cm: aero0.cm_quarter_chord,
    final_cm: cur_aero.cm_quarter_chord,
    iterations: iters,
    converged,
    audit_passed: cert.all_passed,
    history_ld,
  }
}

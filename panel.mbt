///|
/// Reusable pre-factored linear-vorticity streamfunction panel solver (XFOIL-style).
/// Factorizes the influence matrix once per geometry and solves arbitrary angles of
/// attack via exact unit-angle superposition (`alpha=0` and `alpha=90`) or coupled
/// viscous transpiration source RHS back-substitution.
pub struct PanelSolver {
  airfoil : Airfoil
  n_nodes : Int32
  n_panels : Int32
  sharp_te : Bool
  s_coord : Array[Double]
  panel_len : Array[Double]
  panel_tx : Array[Double]
  panel_ty : Array[Double]
  lu : LUFactor
  gamma_0 : Array[Double]
  psi_0 : Double
  gamma_90 : Array[Double]
  psi_90 : Double
}

///|
/// Analytical streamfunction influence coefficients `(a_j, b_j)` of panel `j`
/// (from `p1` to `p2`, length `s_len`) with linear clockwise vorticity
/// `gamma(xi) = gamma_j * (1 - xi/s_len) + gamma_{j+1} * (xi/s_len)` at target point `pt`.
/// Uses the convention `u = dpsi/dy, v = -dpsi/dx` so `psi = +(1/(2*pi)) * int gamma * ln(r) dxi`.
fn panel_vortex_psi_coeffs(
  pt : Point2D,
  p1 : Point2D,
  s_len : Double,
  tx : Double,
  ty : Double,
) -> (Double, Double) {
  let rx = pt.x - p1.x
  let ry = pt.y - p1.y
  let nx = -ty
  let ny = tx
  let x1 = rx * tx + ry * ty
  let x2 = x1 - s_len
  let z = rx * nx + ry * ny
  let r1_sq = x1 * x1 + z * z
  let r2_sq = x2 * x2 + z * z
  let g1 = if r1_sq <= 1.0e-24 { 0.0 } else { 0.5 * @math.ln(r1_sq) }
  let g2 = if r2_sq <= 1.0e-24 { 0.0 } else { 0.5 * @math.ln(r2_sq) }
  let dtheta = if z.abs() <= 1.0e-14 {
    0.0
  } else {
    @math.atan2(z * s_len, x1 * x2 + z * z)
  }
  let i0 = x1 * g1 - x2 * g2 - s_len + z * dtheta
  let j1 = 0.5 * (r1_sq * g1 - r2_sq * g2) - 0.25 * (x1 * x1 - x2 * x2)
  let i1 = x1 * i0 - j1
  let inv_2pi = 0.5 / pi
  let b_coeff = inv_2pi * (i1 / s_len)
  let a_coeff = inv_2pi * (i0 - i1 / s_len)
  (a_coeff, b_coeff)
}

///|
/// Analytical streamfunction influence of a constant-strength unit source panel (`sigma = 1`)
/// from `p1` to `p2` at target point `pt`.
/// For a point source `q`, `psi = +(q/(2*pi)) * atan2(z, x)`.
/// When used on a CCW contour panel, `pt` lies either on the panel (`z=0`) or inside/outside;
/// we use the continuous half-plane angle with cut along the outward normal so the interior
/// boundary remains branch-cut-free for blunt-TE closure and smooth transpiration.
fn panel_source_psi_coeff(
  pt : Point2D,
  p1 : Point2D,
  s_len : Double,
  tx : Double,
  ty : Double,
) -> Double {
  let rx = pt.x - p1.x
  let ry = pt.y - p1.y
  let nx = -ty
  let ny = tx
  let x1 = rx * tx + ry * ty
  let x2 = x1 - s_len
  let z = rx * nx + ry * ny
  let r1_sq = x1 * x1 + z * z
  let r2_sq = x2 * x2 + z * z
  let g1 = if r1_sq <= 1.0e-24 { 0.0 } else { 0.5 * @math.ln(r1_sq) }
  let g2 = if r2_sq <= 1.0e-24 { 0.0 } else { 0.5 * @math.ln(r2_sq) }
  let t1 = if r1_sq <= 1.0e-24 { 0.0 } else { @math.atan2(z, x1) }
  let t2 = if r2_sq <= 1.0e-24 { 0.0 } else { @math.atan2(z, x2) }
  // Integral of atan2(z, x1 - xi) dxi for xi in [0, s_len]
  let val = x1 * t1 - x2 * t2 + z * (g1 - g2)
  val / (2.0 * pi)
}

///|
/// Build and factorize a reusable linear-vorticity streamfunction panel solver for `airfoil`.
pub fn PanelSolver::build(airfoil : Airfoil) -> PanelSolver raise AirfoilError {
  let report = airfoil.validate()
  if !report.valid {
    let msg = if report.issues.is_empty() {
      "invalid airfoil geometry"
    } else {
      report.issues[0].code + ": " + report.issues[0].message
    }
    raise GeometryError(msg)
  }
  let pts = airfoil.points
  let m = pts.length()
  let n_panels = m - 1
  let s_coord = Array::make(m, 0.0)
  let panel_len = Array::make(n_panels, 0.0)
  let panel_tx = Array::make(n_panels, 0.0)
  let panel_ty = Array::make(n_panels, 0.0)
  for j in 0..<n_panels {
    let dx = pts[j + 1].x - pts[j].x
    let dy = pts[j + 1].y - pts[j].y
    let ds = hypot2(dx, dy)
    panel_len[j] = ds
    panel_tx[j] = dx / ds
    panel_ty[j] = dy / ds
    s_coord[j + 1] = s_coord[j] + ds
  }
  let te_dx = pts[0].x - pts[m - 1].x
  let te_dy = pts[0].y - pts[m - 1].y
  let te_gap = hypot2(te_dx, te_dy)
  let le = pts[leading_edge_index(pts)]
  let chord = hypot2(
    0.5 * (pts[0].x + pts[m - 1].x) - le.x,
    0.5 * (pts[0].y + pts[m - 1].y) - le.y,
  )
  let sharp_te = te_gap <= 1.0e-7 * chord

  // Unknowns: gamma_0 .. gamma_{m-1} (m values) and psi_0 (index m) => dim = m + 1.
  let dim = m + 1
  let mat = Array::make(dim * dim, 0.0)

  // Blunt TE closure panel parameters (panel from node m-1 to node 0) if !sharp_te.
  let mut te_sx = 0.0
  let mut te_sy = 0.0
  let mut te_vort_factor = 0.0
  let mut te_src_factor = 0.0
  if !sharp_te {
    te_sx = te_dx / te_gap
    te_sy = te_dy / te_gap
    // Mean TE aft bisector unit vector
    let u_dx = pts[0].x - pts[1].x
    let u_dy = pts[0].y - pts[1].y
    let u_len = hypot2(u_dx, u_dy)
    let l_dx = pts[m - 1].x - pts[m - 2].x
    let l_dy = pts[m - 1].y - pts[m - 2].y
    let l_len = hypot2(l_dx, l_dy)
    let bx = u_dx / u_len + l_dx / l_len
    let by = u_dy / u_len + l_dy / l_len
    let b_len = hypot2(bx, by)
    let t_bx = bx / b_len
    let t_by = by / b_len
    // Outward right normal of TE panel is (te_sy, -te_sx)
    te_src_factor = 0.5 * (t_bx * te_sy - t_by * te_sx)
    te_vort_factor = -0.5 * (t_bx * te_sx + t_by * te_sy)
  }

  // Fill streamfunction boundary equations:
  // For blunt TE: all rows i = 0 .. m-1 are distinct spatial nodes.
  // For sharp TE: nodes 0 .. m-2 are distinct spatial nodes; row m-1 carries the
  // Drela XFOIL sharp-TE third-order extrapolation condition so the system is non-singular.
  let eq_limit = if sharp_te { m - 1 } else { m }
  for i in 0..<eq_limit {
    let row = i * dim
    let pi_pt = pts[i]
    for j in 0..<n_panels {
      let (a_c, b_c) = panel_vortex_psi_coeffs(
        pi_pt,
        pts[j],
        panel_len[j],
        panel_tx[j],
        panel_ty[j],
      )
      mat[row + j] = mat[row + j] + a_c
      mat[row + j + 1] = mat[row + j + 1] + b_c
    }
    if !sharp_te {
      let (ta, tb) = panel_vortex_psi_coeffs(
        pi_pt,
        pts[m - 1],
        te_gap,
        te_sx,
        te_sy,
      )
      let t_vort = ta + tb
      let t_src = panel_source_psi_coeff(
        pi_pt,
        pts[m - 1],
        te_gap,
        te_sx,
        te_sy,
      )
      let coeff = te_vort_factor * t_vort + te_src_factor * t_src
      // Multiply by (gamma_0 - gamma_{m-1})
      mat[row + 0] = mat[row + 0] + coeff
      mat[row + m - 1] = mat[row + m - 1] - coeff
    }
    // -psi_0 term
    mat[row + m] = -1.0
  }

  if sharp_te {
    // Row m-1: XFOIL sharp-TE bisector / third-order vorticity extrapolation:
    // (gamma_0 - 2*gamma_1 + gamma_2) - (gamma_{m-1} - 2*gamma_{m-2} + gamma_{m-3}) = 0
    let r = (m - 1) * dim
    mat[r + 0] = 1.0
    mat[r + 1] = -2.0
    mat[r + 2] = 1.0
    mat[r + m - 3] = -1.0
    mat[r + m - 2] = 2.0
    mat[r + m - 1] = -1.0
  }

  // Row m: Kutta condition gamma_0 + gamma_{m-1} = 0
  let rk = m * dim
  mat[rk + 0] = 1.0
  mat[rk + m - 1] = 1.0

  let lu = LUFactor::factorize(mat, dim)

  // Solve unit-angle RHS vectors:
  // alpha = 0 deg => psi_inf = y  => RHS_i = -y_i
  // alpha = 90 deg => psi_inf = -x => RHS_i = +x_i
  let rhs0 = Array::make(dim, 0.0)
  let rhs90 = Array::make(dim, 0.0)
  for i in 0..<eq_limit {
    rhs0[i] = -pts[i].y
    rhs90[i] = pts[i].x
  }
  let sol0 = lu.solve(rhs0, refine_steps=2)
  let sol90 = lu.solve(rhs90, refine_steps=2)
  let gamma_0 = Array::makei(m, i => sol0[i])
  let gamma_90 = Array::makei(m, i => sol90[i])
  {
    airfoil,
    n_nodes: m,
    n_panels,
    sharp_te,
    s_coord,
    panel_len,
    panel_tx,
    panel_ty,
    lu,
    gamma_0,
    psi_0: sol0[m],
    gamma_90,
    psi_90: sol90[m],
  }
}

///|
/// Apply subsonic compressibility correction to an incompressible pressure coefficient `cp0`.
pub fn apply_compressibility(
  cp0 : Double,
  mach : Double,
  model : CompressibilityModel,
) -> Double {
  if mach <= 1.0e-9 {
    return cp0
  }
  match model {
    Incompressible => cp0
    PrandtlGlauert => {
      let beta = (1.0 - mach * mach).sqrt()
      cp0 / beta
    }
    KarmanTsien => {
      let beta = (1.0 - mach * mach).sqrt()
      let denom = beta + mach * mach / (1.0 + beta) * (0.5 * cp0)
      if denom <= 1.0e-6 {
        cp0 / beta
      } else {
        cp0 / denom
      }
    }
  }
}

///|
/// Exact isentropic sonic pressure coefficient `Cp_crit(M)` for diatomic air (`gamma = 1.4`).
pub fn cp_critical_isentropic(mach : Double) -> Double {
  let g = 1.4
  let m2 = mach * mach
  let ratio = (2.0 + (g - 1.0) * m2) / (g + 1.0)
  let term = @math.pow(ratio, g / (g - 1.0)) - 1.0
  2.0 / (g * m2) * term
}

///|
/// Compute the critical Mach number `M_cr` at which `Cp_min(M_cr) = Cp_crit(M_cr)`
/// using the requested compressibility model (defaults to Karman-Tsien if `Incompressible`).
pub fn compute_critical_mach(
  cp_min_incomp : Double,
  model : CompressibilityModel,
) -> Double? {
  if !is_finite(cp_min_incomp) || cp_min_incomp >= -1.0e-6 {
    return None
  }
  let eff_model = match model {
    Incompressible => KarmanTsien
    other => other
  }
  let mut lo = 0.05
  // Keep hi strictly below the Karman-Tsien denominator pole beta + (1 - beta) * cp0 / 2 = 0.
  let beta_pole = -cp_min_incomp / (2.0 - cp_min_incomp)
  let m_pole = (1.0 - beta_pole * beta_pole).sqrt()
  let mut hi = match eff_model {
    KarmanTsien => min_double(0.995, max_double(0.10, m_pole - 1.0e-4))
    _ => 0.995
  }
  fn diff(m : Double) -> Double {
    apply_compressibility(cp_min_incomp, m, eff_model) -
    cp_critical_isentropic(m)
  }
  // At low Mach, Cp_crit << Cp_min (< 0 is much more negative), so diff(lo) > 0.
  // At high Mach -> 1, Cp_crit -> 0 while Cp_min -> -inf, so diff(hi) < 0.
  if diff(lo) <= 0.0 || diff(hi) >= 0.0 {
    return None
  }
  for _ in 0..<80 {
    let mid = 0.5 * (lo + hi)
    if diff(mid) > 0.0 {
      lo = mid
    } else {
      hi = mid
    }
  }
  Some(0.5 * (lo + hi))
}

///|
/// Find the front stagnation point along the contour where `gamma` crosses from positive
/// (upper surface) to negative (lower surface). Returns `(stagnation_x, stagnation_y, split_index, frac)`.
fn find_stagnation_point(
  pts : Array[Point2D],
  gamma : Array[Double],
) -> (Double, Double, Int32, Double) {
  let m = pts.length()
  let le_idx = leading_edge_index(pts)
  // Search around the leading edge first for a sign change gamma[i] >= 0 and gamma[i+1] <= 0.
  let mut best_i = le_idx
  let mut best_dist = 1.0e30
  let mut found = false
  for i in 0..<(m - 1) {
    if gamma[i] >= 0.0 && gamma[i + 1] <= 0.0 {
      let dist = (i - le_idx).abs().to_double()
      if !found || dist < best_dist {
        best_i = i
        best_dist = dist
        found = true
      }
    }
  }
  if found {
    let dg = gamma[best_i] - gamma[best_i + 1]
    let t = if dg.abs() <= 1.0e-15 { 0.5 } else { gamma[best_i] / dg }
    let tc = clamp_double(t, 0.0, 1.0)
    let sx = pts[best_i].x + tc * (pts[best_i + 1].x - pts[best_i].x)
    let sy = pts[best_i].y + tc * (pts[best_i + 1].y - pts[best_i].y)
    (sx, sy, best_i, tc)
  } else {
    // Fallback to minimum |gamma| node near LE
    let mut min_g = 1.0e30
    let mut idx = le_idx
    for i in 0..<m {
      if gamma[i].abs() < min_g {
        min_g = gamma[i].abs()
        idx = i
      }
    }
    (pts[idx].x, pts[idx].y, idx, 0.0)
  }
}

///|
/// Evaluate full aerodynamic integrals (Cl, Cl_circulation, Cd_inv, Cm_c/4, Cp_min, M_cr, residuals)
/// from a nodal vortex strength solution `(gamma, psi0)`.
fn PanelSolver::assemble_result(
  self : PanelSolver,
  conditions : FlowConditions,
  gamma : Array[Double],
  psi0 : Double,
  rhs_for_residual : Array[Double],
  cl_inviscid_ref : Double,
) -> AeroResult {
  let pts = self.airfoil.points
  let m = self.n_nodes
  let alpha = deg_to_rad(conditions.alpha_deg)
  let ca = @math.cos(alpha)
  let sa = @math.sin(alpha)
  let nodes : Array[NodeAero] = []
  let mut cp_min = 1.0e30
  let mut cp_min_x = 0.0
  for i in 0..<m {
    let g = gamma[i]
    let ue = g.abs()
    let cp0 = 1.0 - ue * ue
    let cp = apply_compressibility(
      cp0,
      conditions.mach,
      conditions.compressibility,
    )
    if cp0 < cp_min {
      cp_min = cp0
      cp_min_x = pts[i].x
    }
    nodes.push({
      index: i,
      x: pts[i].x,
      y: pts[i].y,
      s: self.s_coord[i],
      gamma: g,
      ue,
      cp_incompressible: cp0,
      cp,
    })
  }
  // Surface pressure integration around CCW contour:
  // dFx = -cp * dy, dFy = +cp * dx.
  let mut fx = 0.0
  let mut fy = 0.0
  let mut cm_q = 0.0
  let mut circ = 0.0
  for j in 0..<self.n_panels {
    let p1 = pts[j]
    let p2 = pts[j + 1]
    let dx = p2.x - p1.x
    let dy = p2.y - p1.y
    let xm = 0.5 * (p1.x + p2.x)
    let ym = 0.5 * (p1.y + p2.y)
    let cpm = 0.5 * (nodes[j].cp + nodes[j + 1].cp)
    fx -= cpm * dy
    fy += cpm * dx
    cm_q -= cpm * ((xm - 0.25) * dx + ym * dy)
    circ += 0.5 * (gamma[j] + gamma[j + 1]) * self.panel_len[j]
  }
  // Include blunt-TE base pressure contribution if open TE
  if !self.sharp_te {
    let p1 = pts[m - 1]
    let p2 = pts[0]
    let dx = p2.x - p1.x
    let dy = p2.y - p1.y
    let xm = 0.5 * (p1.x + p2.x)
    let ym = 0.5 * (p1.y + p2.y)
    let cpm = 0.5 * (nodes[m - 1].cp + nodes[0].cp)
    fx -= cpm * dy
    fy += cpm * dx
    cm_q -= cpm * ((xm - 0.25) * dx + ym * dy)
  }
  // Resolve axial/normal forces into freestream wind axes:
  // Lift is perpendicular to freestream: (-sin a, cos a) . (fx, fy)
  // Drag is parallel to freestream:      ( cos a, sin a) . (fx, fy)
  let cl = fy * ca - fx * sa
  let cd_inv = fx * ca + fy * sa
  // Normalize by chord
  let le = pts[leading_edge_index(pts)]
  let chord = hypot2(
    0.5 * (pts[0].x + pts[m - 1].x) - le.x,
    0.5 * (pts[0].y + pts[m - 1].y) - le.y,
  )
  let cl_norm = cl / chord
  let cd_inv_norm = cd_inv / chord
  let cm_norm = cm_q / (chord * chord)
  let cl_circ = 2.0 * circ / chord
  let x_cp = if cl_norm.abs() > 1.0e-4 {
    // Nose-up moment about 0.25: Cm_c/4 = -Cl * (x_cp - 0.25) => x_cp = 0.25 - Cm_c/4 / Cl
    Some(0.25 - cm_norm / cl_norm)
  } else {
    None
  }
  let (stag_x, stag_y, _, _) = find_stagnation_point(pts, gamma)
  let sol_vec = Array::make(m + 1, 0.0)
  for i in 0..<m {
    sol_vec[i] = gamma[i]
  }
  sol_vec[m] = psi0
  let psi_res = self.lu.residual_inf(sol_vec, rhs_for_residual)
  let kutta_res = (gamma[0] + gamma[m - 1]).abs()
  let m_cr = compute_critical_mach(cp_min, conditions.compressibility)
  let cl_inv_val = if cl_inviscid_ref.is_nan() {
    cl_norm
  } else {
    cl_inviscid_ref
  }
  {
    airfoil_name: self.airfoil.name,
    conditions,
    cl: cl_norm,
    cl_inviscid: cl_inv_val,
    cl_circulation: cl_circ,
    cd: 0.0,
    cd_friction: 0.0,
    cd_pressure: 0.0,
    cd_inviscid_residual: cd_inv_norm,
    cm_quarter_chord: cm_norm,
    center_of_pressure_x: x_cp,
    lift_to_drag: None,
    stagnation_x: stag_x,
    stagnation_y: stag_y,
    cp_min,
    cp_min_x,
    critical_mach: m_cr,
    psi0,
    streamfunction_residual: psi_res,
    kutta_residual: kutta_res,
    viscous_iterations: 0,
    converged: true,
    nodes,
    upper_bl: None,
    lower_bl: None,
  }
}

///|
/// Solve inviscid potential flow at `conditions` using exact unit-angle superposition (`O(N)`).
pub fn PanelSolver::solve_inviscid(
  self : PanelSolver,
  conditions : FlowConditions,
) -> AeroResult raise AirfoilError {
  conditions.validate()
  let alpha = deg_to_rad(conditions.alpha_deg)
  let ca = @math.cos(alpha)
  let sa = @math.sin(alpha)
  let m = self.n_nodes
  let gamma = Array::makei(m, i => self.gamma_0[i] * ca + self.gamma_90[i] * sa)
  let psi0 = self.psi_0 * ca + self.psi_90 * sa
  let rhs = Array::make(m + 1, 0.0)
  let eq_limit = if self.sharp_te { m - 1 } else { m }
  for i in 0..<eq_limit {
    rhs[i] = -(self.airfoil.points[i].y * ca - self.airfoil.points[i].x * sa)
  }
  self.assemble_result(conditions, gamma, psi0, rhs, 0.0 / 0.0)
}

///|
/// Solve potential flow with an additional wall-transpiration source distribution
/// `panel_sigma` (length `n_panels`, Lighthill equivalent blowing `v_n = d(Ue * delta*)/ds`)
/// using the already-factored `LUFactor` (`O(N^2)` back-substitution).
pub fn PanelSolver::solve_with_blowing(
  self : PanelSolver,
  conditions : FlowConditions,
  panel_sigma : Array[Double],
  cl_inviscid_ref : Double,
) -> AeroResult raise AirfoilError {
  let alpha = deg_to_rad(conditions.alpha_deg)
  let ca = @math.cos(alpha)
  let sa = @math.sin(alpha)
  let pts = self.airfoil.points
  let m = self.n_nodes
  let eq_limit = if self.sharp_te { m - 1 } else { m }
  let rhs = Array::make(m + 1, 0.0)
  // Cumulative streamfunction offset from wall transpiration along the contour:
  // Since v_n = d(psi_transp)/ds on the solid surface, moving along the wall adds
  // delta_psi_i = sum of transpiration flux from stagnation!
  // Equivalently, solving with constant-source panels of strength sigma_j adds
  // psi_source(x_i, y_i) directly to the streamfunction equation.
  for i in 0..<eq_limit {
    let mut psi_src = 0.0
    for j in 0..<self.n_panels {
      let sig = panel_sigma[j]
      if sig != 0.0 {
        psi_src += sig *
          panel_source_psi_coeff(
            pts[i],
            pts[j],
            self.panel_len[j],
            self.panel_tx[j],
            self.panel_ty[j],
          )
      }
    }
    rhs[i] = -(pts[i].y * ca - pts[i].x * sa) - psi_src
  }
  let sol = self.lu.solve(rhs, refine_steps=1)
  let gamma = Array::makei(m, i => sol[i])
  self.assemble_result(conditions, gamma, sol[m], rhs, cl_inviscid_ref)
}

///|
/// Convenience single-call inviscid panel analysis.
pub fn analyze_inviscid(
  airfoil : Airfoil,
  alpha_deg : Double,
  mach~ : Double = 0.0,
  compressibility~ : CompressibilityModel = KarmanTsien,
) -> AeroResult raise AirfoilError {
  let solver = PanelSolver::build(airfoil)
  let cond : FlowConditions = {
    ..FlowConditions::inviscid(alpha_deg),
    mach,
    compressibility: if mach == 0.0 {
      Incompressible
    } else {
      compressibility
    },
  }
  solver.solve_inviscid(cond)
}

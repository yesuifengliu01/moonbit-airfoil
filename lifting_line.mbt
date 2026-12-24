///|
/// Result of Glauert's (1926) classical thin-airfoil Fourier camber-line theory.
#derive(Debug, ToJson)
pub(all) struct ThinAirfoilResult {
  airfoil_name : String
  alpha_deg : Double
  a0 : Double
  a1 : Double
  a2 : Double
  a3 : Double
  alpha_zero_lift_deg : Double
  cl : Double
  cl_alpha_per_rad : Double
  cm_quarter_chord : Double
  cm_leading_edge : Double
  aerodynamic_center_x : Double
  center_of_pressure_x : Double?
}

///|
/// 3D finite-wing planform family for Prandtl lifting-line analysis.
#derive(Eq, Debug, ToJson)
pub(all) enum WingPlanform {
  Tapered
  Elliptic
}

///|
/// 3D finite-wing geometry specification.
#derive(Debug, ToJson)
pub(all) struct Wing3D {
  name : String
  span : Double
  root_chord : Double
  tip_chord : Double
  twist_deg : Double
  planform : WingPlanform
}

///|
/// Construct a trapezoidal/tapered finite wing (use `tip_chord = root_chord` for rectangular).
pub fn Wing3D::tapered(
  name : String,
  span : Double,
  root_chord : Double,
  tip_chord : Double,
  twist_deg~ : Double = 0.0,
) -> Wing3D raise AirfoilError {
  if !is_finite(span) || span <= 0.0 {
    raise InvalidParameter("wing span must be > 0")
  }
  if !is_finite(root_chord) || root_chord <= 0.0 {
    raise InvalidParameter("wing root_chord must be > 0")
  }
  if !is_finite(tip_chord) || tip_chord <= 0.0 {
    raise InvalidParameter("wing tip_chord must be > 0")
  }
  if !is_finite(twist_deg) || twist_deg.abs() > 30.0 {
    raise InvalidParameter("wing twist_deg must be finite and within [-30, 30]")
  }
  { name, span, root_chord, tip_chord, twist_deg, planform: Tapered, }
}

///|
/// Construct an ideal elliptic-planform finite wing with root chord `root_chord`.
pub fn Wing3D::elliptic(
  name : String,
  span : Double,
  root_chord : Double,
  twist_deg~ : Double = 0.0,
) -> Wing3D raise AirfoilError {
  if !is_finite(span) || span <= 0.0 {
    raise InvalidParameter("wing span must be > 0")
  }
  if !is_finite(root_chord) || root_chord <= 0.0 {
    raise InvalidParameter("wing root_chord must be > 0")
  }
  if !is_finite(twist_deg) || twist_deg.abs() > 30.0 {
    raise InvalidParameter("wing twist_deg must be finite and within [-30, 30]")
  }
  { name, span, root_chord, tip_chord: 0.0, twist_deg, planform: Elliptic, }
}

///|
/// Local chord `c(theta)` at Glauert spanwise angle `theta in (0, pi/2]` (`y = -0.5*b*cos(theta)`).
pub fn Wing3D::chord_at_theta(self : Wing3D, theta : Double) -> Double {
  match self.planform {
    Elliptic => self.root_chord * max_double(@math.sin(theta), 1.0e-9)
    Tapered => {
      let eta = @math.cos(theta).abs()
      self.root_chord + (self.tip_chord - self.root_chord) * eta
    }
  }
}

///|
/// Planform reference area `S`.
pub fn Wing3D::area(self : Wing3D) -> Double {
  match self.planform {
    Elliptic => 0.25 * pi * self.span * self.root_chord
    Tapered => 0.5 * self.span * (self.root_chord + self.tip_chord)
  }
}

///|
/// Geometric aspect ratio `AR = b^2 / S`.
pub fn Wing3D::aspect_ratio(self : Wing3D) -> Double {
  self.span * self.span / self.area()
}

///|
/// Mean aerodynamic chord (MAC).
pub fn Wing3D::mean_aerodynamic_chord(self : Wing3D) -> Double {
  match self.planform {
    Elliptic => 8.0 / (3.0 * pi) * self.root_chord
    Tapered => {
      let lam = self.tip_chord / self.root_chord
      2.0 / 3.0 * self.root_chord * (1.0 + lam + lam * lam) / (1.0 + lam)
    }
  }
}

///|
/// One spanwise station along the semi-span `eta = 2y / b in [0, 1]`.
#derive(Debug, ToJson)
pub(all) struct WingSpanStation {
  theta_rad : Double
  y : Double
  eta : Double
  chord : Double
  twist_deg : Double
  alpha_induced_deg : Double
  alpha_effective_deg : Double
  gamma : Double
  cl_local : Double
  cd_profile_local : Double
  lift_per_span : Double
}

///|
/// Complete 3D finite-wing aerodynamic solution from Prandtl's lifting-line theory
/// coupled with 2D airfoil section characteristics.
#derive(Debug, ToJson)
pub(all) struct Wing3DResult {
  wing : Wing3D
  airfoil_name : String
  alpha_deg : Double
  area : Double
  aspect_ratio : Double
  mean_aerodynamic_chord : Double
  section_cl_alpha_per_rad : Double
  section_alpha_zero_lift_deg : Double
  cl_3d : Double
  cl_alpha_3d_per_rad : Double
  cd_induced : Double
  cd_profile : Double
  cd_total : Double
  oswald_efficiency : Double
  induced_drag_factor_delta : Double
  lift_to_drag_3d : Double?
  root_bending_coeff : Double
  spanwise_cp_eta : Double
  fourier_odd_coeffs : Array[Double]
  stations : Array[WingSpanStation]
}

///|
/// Analyze an arbitrary airfoil with Glauert's (1926) classical thin-airfoil theory
/// by integrating the camber-line slope `dz_c/dx` in cosine coordinates `x = 0.5*(1 - cos(theta))`.
pub fn analyze_thin_airfoil(
  airfoil : Airfoil,
  alpha_deg : Double,
  n_quad~ : Int32 = 240,
) -> ThinAirfoilResult raise AirfoilError {
  if !is_finite(alpha_deg) || alpha_deg.abs() > 45.0 {
    raise InvalidParameter("alpha_deg must be finite and within [-45, 45]")
  }
  if n_quad < 40 || n_quad > 2000 {
    raise InvalidParameter("n_quad must be in [40, 2000]")
  }
  let report = airfoil.validate()
  if !report.valid {
    raise GeometryError("invalid airfoil geometry for thin-airfoil analysis")
  }
  // Extract unit-chord upper and lower surfaces preserving pitch datum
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
    airfoil
  } else {
    airfoil.normalize_chord()
  }
  let (upper, lower) = split_surfaces_le_to_te(aligned)
  fn camber_at(x : Double) -> Double {
    0.5 * (interp_surface_y(upper, x) + interp_surface_y(lower, x))
  }

  let dtheta = pi / n_quad.to_double()
  let mut int_dz = 0.0
  let mut int_dz_c1 = 0.0
  let mut int_dz_c2 = 0.0
  let mut int_dz_c3 = 0.0
  for k in 0..<n_quad {
    let th0 = k.to_double() * dtheta
    let th1 = (k + 1).to_double() * dtheta
    let thm = 0.5 * (th0 + th1)
    let x0 = 0.5 * (1.0 - @math.cos(th0))
    let x1 = 0.5 * (1.0 - @math.cos(th1))
    let dx = x1 - x0
    let dz_dx = if dx.abs() <= 1.0e-14 {
      0.0
    } else {
      (camber_at(x1) - camber_at(x0)) / dx
    }
    int_dz += dz_dx * dtheta
    int_dz_c1 += dz_dx * @math.cos(thm) * dtheta
    int_dz_c2 += dz_dx * @math.cos(2.0 * thm) * dtheta
    int_dz_c3 += dz_dx * @math.cos(3.0 * thm) * dtheta
  }

  let alpha_rad = deg_to_rad(alpha_deg)
  let a0 = alpha_rad - int_dz / pi
  let a1 = 2.0 / pi * int_dz_c1
  let a2 = 2.0 / pi * int_dz_c2
  let a3 = 2.0 / pi * int_dz_c3
  let alpha_l0_rad = (int_dz - int_dz_c1) / pi
  let cl = pi * (2.0 * a0 + a1)
  let cm_c4 = 0.25 * pi * (a2 - a1)
  let cm_le = -0.5 * pi * (a0 + a1 - 0.5 * a2)
  let x_cp = if cl.abs() > 1.0e-5 { Some(0.25 - cm_c4 / cl) } else { None }
  {
    airfoil_name: airfoil.name,
    alpha_deg,
    a0,
    a1,
    a2,
    a3,
    alpha_zero_lift_deg: rad_to_deg(alpha_l0_rad),
    cl,
    cl_alpha_per_rad: 2.0 * pi,
    cm_quarter_chord: cm_c4,
    cm_leading_edge: cm_le,
    aerodynamic_center_x: 0.25,
    center_of_pressure_x: x_cp,
  }
}

///|
/// Solve Prandtl's (1918) 3D finite-wing monoplane lifting-line equations directly from
/// prescribed 2D section aerodynamic properties `(section_cl_alpha_per_rad, section_alpha_l0_deg)`.
///
/// For an untwisted elliptic wing, this reproduces the exact analytical solution:
/// `CL_3D = a0 * (alpha - alpha_L0) / (1 + a0 / (pi * AR))` and Oswald efficiency `e = 1.0`
/// to machine precision (`< 1e-12`).
pub fn solve_lifting_line_section(
  wing : Wing3D,
  airfoil_name : String,
  section_cl_alpha_per_rad : Double,
  section_alpha_zero_lift_deg : Double,
  alpha_deg : Double,
  section_cd_profile~ : Double = 0.0,
  n_terms~ : Int32 = 25,
) -> Wing3DResult raise AirfoilError {
  if !is_finite(section_cl_alpha_per_rad) || section_cl_alpha_per_rad <= 0.5 {
    raise InvalidParameter("section_cl_alpha_per_rad must be > 0.5")
  }
  if !is_finite(section_alpha_zero_lift_deg) || !is_finite(alpha_deg) {
    raise InvalidParameter("angles must be finite")
  }
  if !is_finite(section_cd_profile) || section_cd_profile < 0.0 {
    raise InvalidParameter("section_cd_profile must be >= 0")
  }
  if n_terms < 3 || n_terms > 80 {
    raise InvalidParameter("n_terms must be in [3, 80]")
  }
  let n = n_terms
  let b = wing.span
  let area = wing.area()
  let ar = wing.aspect_ratio()
  let mac = wing.mean_aerodynamic_chord()
  let a0 = section_cl_alpha_per_rad
  let alpha_l0_rad = deg_to_rad(section_alpha_zero_lift_deg)
  let alpha_root_rad = deg_to_rad(alpha_deg)
  let twist_rad = deg_to_rad(wing.twist_deg)

  // Symmetric half-span Glauert collocation stations: theta_k in (0, pi/2]
  // Note: theta = pi/2 corresponds to wing root (eta = 0); theta -> 0 corresponds to wingtip (eta -> 1).
  let thetas = Array::makei(n, k => {
    (k + 1).to_double() * (0.5 * pi) / n.to_double()
  })
  let mat = Array::make(n * n, 0.0)
  let rhs = Array::make(n, 0.0)
  let rhs_unit = Array::make(n, 0.0)
  for k in 0..<n {
    let th = thetas[k]
    let sin_th = @math.sin(th)
    let eta = @math.cos(th)
    let c_k = wing.chord_at_theta(th)
    let mu_k = a0 * c_k / (4.0 * b)
    let alpha_geom_k = alpha_root_rad + twist_rad * eta
    let row = k * n
    for m in 0..<n {
      let odd = 2 * m + 1
      let sin_m = @math.sin(odd.to_double() * th)
      mat[row + m] = (sin_th + odd.to_double() * mu_k) * sin_m
    }
    rhs[k] = mu_k * sin_th * (alpha_geom_k - alpha_l0_rad)
    rhs_unit[k] = mu_k * sin_th
  }

  let lu = LUFactor::factorize(mat, n)
  let coeffs = lu.solve(rhs, refine_steps=2)
  let coeffs_unit = lu.solve(rhs_unit, refine_steps=2)

  let a1 = coeffs[0]
  let cl_3d = pi * ar * a1
  let cl_alpha_3d = pi * ar * coeffs_unit[0]
  let mut sum_odd_sq = 0.0
  for m in 0..<n {
    let odd = (2 * m + 1).to_double()
    sum_odd_sq += odd * coeffs[m] * coeffs[m]
  }
  let cd_induced = pi * ar * sum_odd_sq
  let mut delta = 0.0
  let mut oswald = 1.0
  if a1.abs() > 1.0e-12 {
    delta = sum_odd_sq / (a1 * a1) - 1.0
    oswald = 1.0 / (1.0 + max_double(delta, 0.0))
  }

  // Evaluate spanwise stations from root (eta = 0) to tip (eta -> 1)
  let stations : Array[WingSpanStation] = []
  let mut k_rev = n - 1
  while k_rev >= 0 {
    let th = thetas[k_rev]
    let sin_th = @math.sin(th)
    let eta = @math.cos(th)
    let y = 0.5 * b * eta
    let c_k = wing.chord_at_theta(th)
    let mut sum_g = 0.0
    let mut alpha_i = 0.0
    for m in 0..<n {
      let odd = (2 * m + 1).to_double()
      let s_m = @math.sin(odd * th)
      sum_g += coeffs[m] * s_m
      alpha_i += odd * coeffs[m] * s_m / sin_th
    }
    let gamma = 2.0 * b * sum_g
    let cl_loc = 2.0 * gamma / max_double(c_k, 1.0e-12)
    let twist_loc = wing.twist_deg * eta
    let alpha_eff = alpha_deg + twist_loc - rad_to_deg(alpha_i)
    stations.push({
      theta_rad: th,
      y,
      eta,
      chord: c_k,
      twist_deg: twist_loc,
      alpha_induced_deg: rad_to_deg(alpha_i),
      alpha_effective_deg: alpha_eff,
      gamma,
      cl_local: cl_loc,
      cd_profile_local: section_cd_profile,
      lift_per_span: cl_loc * c_k,
    })
    k_rev -= 1
  }

  // Analytical root bending moment integral over half-span theta in [0, pi/2]:
  // M_root / (q * S * b/2) = (2 / (S * b/2)) * int_0^{b/2} y * 2 * Gamma(y) dy
  // Substitute y = (b/2)*cos(theta), dy = -(b/2)*sin(theta) dtheta:
  // int_0^{pi/2} cos(theta) * sin(theta) * sin((2m+1)*theta) dtheta
  // Computed accurately via 200-point midpoint quadrature along theta in [0, pi/2].
  let n_int = 200
  let dth = 0.5 * pi / n_int.to_double()
  let mut int_lift = 0.0
  let mut int_moment = 0.0
  for q in 0..<n_int {
    let th = (q.to_double() + 0.5) * dth
    let eta = @math.cos(th)
    let sin_th = @math.sin(th)
    let mut sum_g = 0.0
    for m in 0..<n {
      sum_g += coeffs[m] * @math.sin((2 * m + 1).to_double() * th)
    }
    let dy_dth = 0.5 * b * sin_th
    let l_local = 4.0 * b * sum_g // = c * cl (since Gamma = 2*b*sum_g and c*cl = 2*Gamma)
    int_lift += l_local * dy_dth * dth
    int_moment += eta * l_local * dy_dth * dth
  }
  let spanwise_cp_eta = if int_lift.abs() > 1.0e-12 {
    int_moment / int_lift
  } else {
    4.0 / (3.0 * pi)
  }
  let root_bending_coeff = 2.0 * int_moment / area
  let cd_total = section_cd_profile + cd_induced
  let ld_3d = if cd_total > 1.0e-9 { Some(cl_3d / cd_total) } else { None }
  {
    wing,
    airfoil_name,
    alpha_deg,
    area,
    aspect_ratio: ar,
    mean_aerodynamic_chord: mac,
    section_cl_alpha_per_rad: a0,
    section_alpha_zero_lift_deg,
    cl_3d,
    cl_alpha_3d_per_rad: cl_alpha_3d,
    cd_induced,
    cd_profile: section_cd_profile,
    cd_total,
    oswald_efficiency: oswald,
    induced_drag_factor_delta: max_double(delta, 0.0),
    lift_to_drag_3d: ld_3d,
    root_bending_coeff,
    spanwise_cp_eta,
    fourier_odd_coeffs: coeffs,
    stations,
  }
}

///|
/// Coupled 2D-to-3D Finite-Wing Solver: builds a 2D `PanelSolver` on `airfoil`, extracts
/// its actual 2D lift-curve slope `a0` and zero-lift angle `alpha_L0`, solves Prandtl's
/// 3D lifting-line system on `wing`, and (when `conditions.viscous` is true) integrates
/// local viscous profile drag `Cd_0` across the span using the 2D boundary-layer solver.
pub fn solve_lifting_line(
  wing : Wing3D,
  airfoil : Airfoil,
  conditions : FlowConditions,
  n_terms~ : Int32 = 25,
) -> Wing3DResult raise AirfoilError {
  conditions.validate()
  let solver = PanelSolver::build(airfoil)
  // Extract exact 2D section lift slope and zero-lift angle from the 2D panel solver
  let r0 = solver.solve({
    ..conditions,
    alpha_deg: 0.0,
    viscous: false,
    coupled: false,
  })
  let r4 = solver.solve({
    ..conditions,
    alpha_deg: 4.0,
    viscous: false,
    coupled: false,
  })
  let a0 = (r4.cl - r0.cl) / deg_to_rad(4.0)
  let alpha_l0_deg = -rad_to_deg(r0.cl / a0)

  let base = solve_lifting_line_section(
    wing,
    airfoil.name,
    a0,
    alpha_l0_deg,
    conditions.alpha_deg,
    section_cd_profile=0.0,
    n_terms~,
  )
  if !conditions.viscous {
    return base
  }

  // Spanwise viscous profile drag integration:
  // Evaluate 2D viscous boundary-layer drag across representative effective-alpha stations
  // (scaling local Re by c(y) / MAC) and integrate Cd_0 = (2/S) * int_0^{b/2} c(y) * cd(y) dy.
  let mac = base.mean_aerodynamic_chord
  let n_st = base.stations.length()
  let updated_stations : Array[WingSpanStation] = []
  let mut int_cd_num = 0.0
  let mut int_area_num = 0.0
  // Cache viscous evaluations across a compact 5-station spanwise grid to keep 3D solve crisp
  let sample_count = 5
  let samp_eta : Array[Double] = []
  let samp_cd : Array[Double] = []
  for s in 0..<sample_count {
    let idx = s * (n_st - 1) / (sample_count - 1)
    let st = base.stations[idx]
    let re_loc = max_double(conditions.reynolds * (st.chord / mac), 2.0e4)
    let a_loc = clamp_double(st.alpha_effective_deg, -12.0, 14.0)
    let res_loc = solver.solve({
      ..conditions,
      alpha_deg: a_loc,
      reynolds: re_loc,
      viscous: true,
      coupled: conditions.coupled,
    })
    samp_eta.push(st.eta)
    samp_cd.push(res_loc.cd)
  }
  fn interp_cd(eta_q : Double) -> Double {
    if eta_q <= samp_eta[0] {
      return samp_cd[0]
    }
    if eta_q >= samp_eta[sample_count - 1] {
      return samp_cd[sample_count - 1]
    }
    for k in 0..<(sample_count - 1) {
      if eta_q >= samp_eta[k] && eta_q <= samp_eta[k + 1] {
        let d = samp_eta[k + 1] - samp_eta[k]
        let t = if d.abs() <= 1.0e-12 { 0.5 } else { (eta_q - samp_eta[k]) / d }
        return samp_cd[k] + t * (samp_cd[k + 1] - samp_cd[k])
      }
    }
    samp_cd[sample_count - 1]
  }

  for i in 0..<n_st {
    let st = base.stations[i]
    let cd_loc = interp_cd(st.eta)
    updated_stations.push({ ..st, cd_profile_local: cd_loc, })
  }
  // Trapezoidal integration of c(y) * cd(y) along half-span y from root to tip
  for i in 0..<(n_st - 1) {
    let a = updated_stations[i]
    let b_st = updated_stations[i + 1]
    let dy = (b_st.y - a.y).abs()
    int_cd_num += 0.5 *
      (a.chord * a.cd_profile_local + b_st.chord * b_st.cd_profile_local) *
      dy
    int_area_num += 0.5 * (a.chord + b_st.chord) * dy
  }
  // Include small tip cap segment from last collocation point to y = b/2
  let last = updated_stations[n_st - 1]
  let dy_tip = max_double(0.5 * wing.span - last.y, 0.0)
  int_cd_num += 0.5 * last.chord * last.cd_profile_local * dy_tip
  int_area_num += 0.5 * last.chord * dy_tip

  let cd_profile = if int_area_num > 1.0e-12 {
    int_cd_num / int_area_num
  } else {
    samp_cd[0]
  }
  let cd_total = cd_profile + base.cd_induced
  let ld_3d = if cd_total > 1.0e-9 { Some(base.cl_3d / cd_total) } else { None }
  {
    ..base,
    cd_profile,
    cd_total,
    lift_to_drag_3d: ld_3d,
    stations: updated_stations,
  }
}

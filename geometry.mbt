///|
/// NACA thickness half-width y_t(x) for thickness ratio `t` (e.g. 0.12 for 12%).
fn naca_thickness(x : Double, t : Double, closed_te : Bool) -> Double {
  let xc = clamp_double(x, 0.0, 1.0)
  let a4 = if closed_te { -0.1036 } else { -0.1015 }
  5.0 *
  t *
  (
    0.2969 * xc.sqrt() -
    0.1260 * xc -
    0.3516 * xc * xc +
    0.2843 * xc * xc * xc +
    a4 * xc * xc * xc * xc
  )
}

///|
/// Generate a standard NACA 4-digit airfoil (e.g. `"0012"`, `"2412"`, `"4415"`).
/// Output contour is ordered counter-clockwise in Selig convention with `n_panels` panels
/// (cosine-clustered near leading and trailing edges).
pub fn Airfoil::naca4(
  code : String,
  n_panels~ : Int32 = 120,
  closed_te~ : Bool = true,
) -> Airfoil raise AirfoilError {
  if code.length() != 4 {
    raise InvalidParameter("NACA 4-digit code must have 4 digits, got " + code)
  }
  if n_panels < 16 || n_panels > 1000 {
    raise InvalidParameter("n_panels must be in [16, 1000]")
  }
  let digits : Array[Int32] = []
  for ch in code.to_array() {
    if ch < '0' || ch > '9' {
      raise InvalidParameter("NACA 4-digit code must contain only ASCII digits")
    }
    digits.push(ch.to_int() - '0'.to_int())
  }
  let m = digits[0].to_double() / 100.0
  let p = digits[1].to_double() / 10.0
  let t = (digits[2] * 10 + digits[3]).to_double() / 100.0
  if t <= 0.0 || t > 0.50 {
    raise InvalidParameter("NACA thickness ratio must lie in (0, 50%]")
  }
  if m > 0.0 && (p <= 0.0 || p >= 1.0) {
    raise InvalidParameter(
      "cambered NACA 4-digit code requires second digit in 1..9",
    )
  }
  let half = n_panels / 2
  let upper : Array[Point2D] = []
  let lower : Array[Point2D] = []
  for i in 0..<=half {
    let beta = pi * i.to_double() / half.to_double()
    let x = 0.5 * (1.0 - @math.cos(beta))
    let yt = naca_thickness(x, t, closed_te)
    let mut yc = 0.0
    let mut dyc = 0.0
    if m > 0.0 {
      if x < p {
        yc = m / (p * p) * (2.0 * p * x - x * x)
        dyc = 2.0 * m / (p * p) * (p - x)
      } else {
        let omp = 1.0 - p
        yc = m / (omp * omp) * (1.0 - 2.0 * p + 2.0 * p * x - x * x)
        dyc = 2.0 * m / (omp * omp) * (p - x)
      }
    }
    let theta = @math.atan(dyc)
    let st = @math.sin(theta)
    let ct = @math.cos(theta)
    upper.push({ x: x - yt * st, y: yc + yt * ct, })
    lower.push({ x: x + yt * st, y: yc - yt * ct, })
  }
  // Ensure exact LE (0,0) and clean TE closure if closed_te
  upper[0] = { x: 0.0, y: 0.0, }
  lower[0] = { x: 0.0, y: 0.0, }
  if closed_te {
    upper[half] = { x: 1.0, y: 0.0, }
    lower[half] = { x: 1.0, y: 0.0, }
  }
  let pts : Array[Point2D] = []
  let mut k = half
  while k >= 0 {
    pts.push(upper[k])
    k -= 1
  }
  for j in 1..<=half {
    pts.push(lower[j])
  }
  { name: "NACA " + code, points: pts, }
}

///|
/// Tabulated NACA 5-digit standard & reflex camber constants (Abbott & von Doenhoff).
/// Returns `(m_pos, k1, k2_over_k1)` for standard (`reflex=false`) or reflex (`reflex=true`) mean lines.
fn naca5_camber_params(
  p_digit : Int32,
  reflex : Bool,
) -> (Double, Double, Double) raise AirfoilError {
  if !reflex {
    match p_digit {
      1 => (0.0580, 361.400, 0.0)
      2 => (0.1260, 51.640, 0.0)
      3 => (0.2025, 15.957, 0.0)
      4 => (0.2900, 6.643, 0.0)
      5 => (0.3910, 3.230, 0.0)
      _ =>
        raise InvalidParameter(
          "unsupported NACA 5-digit camber position digit: " +
          p_digit.to_string() +
          " (expected 1..5)",
        )
    }
  } else {
    match p_digit {
      2 => (0.1300, 51.990, 0.000764)
      3 => (0.2170, 15.793, 0.00677)
      4 => (0.3180, 6.520, 0.0303)
      5 => (0.4410, 3.191, 0.1355)
      _ =>
        raise InvalidParameter(
          "unsupported NACA 5-digit reflex camber position digit: " +
          p_digit.to_string() +
          " (expected 2..5)",
        )
    }
  }
}

///|
/// Generate a standard or reflex NACA 5-digit airfoil (e.g. `"23012"`, `"23015"`, `"24112"`).
pub fn Airfoil::naca5(
  code : String,
  n_panels~ : Int32 = 120,
  closed_te~ : Bool = true,
) -> Airfoil raise AirfoilError {
  if code.length() != 5 {
    raise InvalidParameter("NACA 5-digit code must have 5 digits, got " + code)
  }
  if n_panels < 16 || n_panels > 1000 {
    raise InvalidParameter("n_panels must be in [16, 1000]")
  }
  let digits : Array[Int32] = []
  for ch in code.to_array() {
    if ch < '0' || ch > '9' {
      raise InvalidParameter("NACA 5-digit code must contain only ASCII digits")
    }
    digits.push(ch.to_int() - '0'.to_int())
  }
  let cl_design = 0.15 * digits[0].to_double()
  let p_digit = digits[1]
  let reflex_flag = digits[2]
  if reflex_flag != 0 && reflex_flag != 1 {
    raise InvalidParameter(
      "third digit of NACA 5-digit code must be 0 (standard) or 1 (reflex)",
    )
  }
  let reflex = reflex_flag == 1
  let t = (digits[3] * 10 + digits[4]).to_double() / 100.0
  if t <= 0.0 || t > 0.50 {
    raise InvalidParameter("NACA thickness ratio must lie in (0, 50%]")
  }
  let (r, k1_base, k2_ratio) = naca5_camber_params(p_digit, reflex)
  let scale = cl_design / 0.3
  let k1 = k1_base * scale
  let half = n_panels / 2
  let upper : Array[Point2D] = []
  let lower : Array[Point2D] = []
  for i in 0..<=half {
    let beta = pi * i.to_double() / half.to_double()
    let x = 0.5 * (1.0 - @math.cos(beta))
    let yt = naca_thickness(x, t, closed_te)
    let mut yc = 0.0
    let mut dyc = 0.0
    if !reflex {
      if x < r {
        yc = k1 / 6.0 * (x * x * x - 3.0 * r * x * x + r * r * (3.0 - r) * x)
        dyc = k1 / 6.0 * (3.0 * x * x - 6.0 * r * x + r * r * (3.0 - r))
      } else {
        yc = k1 * r * r * r / 6.0 * (1.0 - x)
        dyc = -k1 * r * r * r / 6.0
      }
    } else {
      let omr = 1.0 - r
      if x < r {
        let xm = x - r
        yc = k1 /
          6.0 *
          (
            xm * xm * xm -
            k2_ratio * omr * omr * omr * x -
            r * r * r * x +
            r * r * r
          )
        dyc = k1 /
          6.0 *
          (3.0 * xm * xm - k2_ratio * omr * omr * omr - r * r * r)
      } else {
        let xm = x - r
        yc = k1 /
          6.0 *
          (
            k2_ratio * xm * xm * xm -
            k2_ratio * omr * omr * omr * x -
            r * r * r * x +
            r * r * r
          )
        dyc = k1 /
          6.0 *
          (3.0 * k2_ratio * xm * xm - k2_ratio * omr * omr * omr - r * r * r)
      }
    }
    let theta = @math.atan(dyc)
    let st = @math.sin(theta)
    let ct = @math.cos(theta)
    upper.push({ x: x - yt * st, y: yc + yt * ct, })
    lower.push({ x: x + yt * st, y: yc - yt * ct, })
  }
  upper[0] = { x: 0.0, y: 0.0, }
  lower[0] = { x: 0.0, y: 0.0, }
  if closed_te {
    upper[half] = { x: 1.0, y: 0.0, }
    lower[half] = { x: 1.0, y: 0.0, }
  }
  let pts : Array[Point2D] = []
  let mut k = half
  while k >= 0 {
    pts.push(upper[k])
    k -= 1
  }
  for j in 1..<=half {
    pts.push(lower[j])
  }
  { name: "NACA " + code, points: pts, }
}

///|
/// Complex power (re + i*im)^p for real exponent p.
fn cpow(re : Double, im : Double, p : Double) -> (Double, Double) {
  let r = hypot2(re, im)
  if r <= 1.0e-30 {
    return (0.0, 0.0)
  }
  let ang = @math.atan2(im, re)
  let rp = @math.pow(r, p)
  (rp * @math.cos(p * ang), rp * @math.sin(p * ang))
}

///|
/// Complex division (a + i*b) / (c + i*d).
fn cdiv(a : Double, b : Double, c : Double, d : Double) -> (Double, Double) {
  let denom = c * c + d * d
  ((a * c + b * d) / denom, (b * c - a * d) / denom)
}

///|
/// Generate an exact Karman-Trefftz conformal airfoil (reduces to Joukowsky when `te_angle_deg == 0`).
/// `mu_x < 0` controls thickness (e.g. `-0.08` ~ 10% thick), `mu_y >= 0` controls camber (e.g. `0.05`).
/// Output is chord-normalized to `[0, 1]` in counter-clockwise Selig order.
pub fn Airfoil::karman_trefftz(
  mu_x : Double,
  mu_y : Double,
  te_angle_deg~ : Double = 0.0,
  n_panels~ : Int32 = 120,
) -> Airfoil raise AirfoilError {
  if !is_finite(mu_x) || !is_finite(mu_y) || !is_finite(te_angle_deg) {
    raise InvalidParameter("Karman-Trefftz parameters must be finite")
  }
  if mu_x >= 0.0 || mu_x < -0.5 {
    raise InvalidParameter(
      "mu_x must lie in [-0.5, 0) for positive airfoil thickness",
    )
  }
  if mu_y.abs() > 0.35 {
    raise InvalidParameter("|mu_y| must be <= 0.35")
  }
  if te_angle_deg < 0.0 || te_angle_deg > 45.0 {
    raise InvalidParameter("te_angle_deg must lie in [0, 45]")
  }
  if n_panels < 16 || n_panels > 1000 {
    raise InvalidParameter("n_panels must be in [16, 1000]")
  }
  let a = 1.0
  let radius = hypot2(a - mu_x, mu_y)
  let beta = @math.asin(clamp_double(mu_y / radius, -1.0, 1.0))
  let lam = 2.0 - deg_to_rad(te_angle_deg) / pi
  let raw : Array[Point2D] = []
  for i in 0..<=n_panels {
    let theta = -beta + 2.0 * pi * i.to_double() / n_panels.to_double()
    let zr = mu_x + radius * @math.cos(theta)
    let zi = mu_y + radius * @math.sin(theta)
    let (xr, yi) = if te_angle_deg == 0.0 {
      // Exact Joukowsky z = zeta + a^2 / zeta
      let denom = zr * zr + zi * zi
      (zr + a * a * zr / denom, zi - a * a * zi / denom)
    } else if i == 0 || i == n_panels {
      (lam * a, 0.0)
    } else {
      let (p_re, p_im) = cpow(zr + a, zi, lam)
      let (m_re, m_im) = cpow(zr - a, zi, lam)
      let (q_re, q_im) = cdiv(
        p_re + m_re,
        p_im + m_im,
        p_re - m_re,
        p_im - m_im,
      )
      (lam * a * q_re, lam * a * q_im)
    }
    raw.push({ x: xr, y: yi, })
  }
  let name = if te_angle_deg == 0.0 {
    "Joukowsky(" + fmt_fixed(mu_x, 3) + "," + fmt_fixed(mu_y, 3) + ")"
  } else {
    "KarmanTrefftz(" +
    fmt_fixed(mu_x, 3) +
    "," +
    fmt_fixed(mu_y, 3) +
    "," +
    fmt_fixed(te_angle_deg, 1) +
    "deg)"
  }
  let foil : Airfoil = { name, points: raw, }
  foil.normalize_chord()
}

///|
/// Generate an exact Joukowsky conformal airfoil (`te_angle_deg = 0`).
pub fn Airfoil::joukowsky(
  mu_x : Double,
  mu_y : Double,
  n_panels~ : Int32 = 120,
) -> Airfoil raise AirfoilError {
  Airfoil::karman_trefftz(mu_x, mu_y, te_angle_deg=0.0, n_panels~)
}

///|
/// Compute the exact analytical conformal-mapping potential-flow solution on a
/// normalized Joukowsky airfoil at angle of attack `alpha_deg`.
/// Provides an exact mathematical oracle for `Cl`, `Cm_c/4`, surface velocity `Ue`, and `Cp`.
pub fn joukowsky_exact(
  mu_x : Double,
  mu_y : Double,
  alpha_deg : Double,
  n_panels~ : Int32 = 120,
) -> JoukowskyExact raise AirfoilError {
  let foil = Airfoil::joukowsky(mu_x, mu_y, n_panels~)
  let a = 1.0
  let radius = hypot2(a - mu_x, mu_y)
  let beta = @math.asin(clamp_double(mu_y / radius, -1.0, 1.0))
  // Find exact unnormalized leading-edge and trailing-edge points to obtain chord & rotation.
  let te_x = 2.0 * a
  let te_y = 0.0
  let mut le_x = 1.0e30
  let mut le_y = 0.0
  let dense = 2000
  for k in 0..<dense {
    let th = -beta + 2.0 * pi * k.to_double() / dense.to_double()
    let zr = mu_x + radius * @math.cos(th)
    let zi = mu_y + radius * @math.sin(th)
    let denom = zr * zr + zi * zi
    let x = zr + a * a * zr / denom
    let y = zi - a * a * zi / denom
    if x < le_x {
      le_x = x
      le_y = y
    }
  }
  let chord_dx = te_x - le_x
  let chord_dy = te_y - le_y
  let chord = hypot2(chord_dx, chord_dy)
  // Rotation angle of unnormalized chord relative to real axis:
  let chord_rot = @math.atan2(chord_dy, chord_dx)
  // Effective freestream angle in unnormalized z-plane so flow meets normalized chord at alpha_deg:
  let alpha_eff = deg_to_rad(alpha_deg) + chord_rot
  // Exact Kutta-Joukowski lift coefficient: Cl = 8 * pi * R * sin(alpha_eff + beta) / chord
  let cl = 8.0 * pi * radius * @math.sin(alpha_eff + beta) / chord
  // Evaluate exact Ue and Cp at the panel nodes.
  let ue_arr : Array[Double] = []
  let cp_arr : Array[Double] = []
  for i in 0..<=n_panels {
    let th = -beta + 2.0 * pi * i.to_double() / n_panels.to_double()
    let speed = if i == 0 || i == n_panels {
      // Exact L'Hopital limit at the sharp cusp TE (zeta = +a, theta = -beta):
      // dz/dzeta = 0 at TE, while cylinder tangent speed also vanishes;
      // q_te / V_inf = cos(alpha_eff + beta) * a / R -> wait: |dz/dzeta| ~ 2*R*dtheta / a,
      // |q_theta| ~ 2*V_inf*cos(alpha_eff + beta)*dtheta => speed = (a/R)*cos(alpha_eff + beta)
      a / radius * @math.cos(alpha_eff + beta).abs()
    } else {
      let zr = mu_x + radius * @math.cos(th)
      let zi = mu_y + radius * @math.sin(th)
      let z2_r = zr * zr - zi * zi
      let z2_i = 2.0 * zr * zi
      let (inv_r, inv_i) = cdiv(a * a, 0.0, z2_r, z2_i)
      let dz_mag = hypot2(1.0 - inv_r, -inv_i)
      let q_cyl = 2.0 *
        (@math.sin(th - alpha_eff) + @math.sin(alpha_eff + beta)).abs()
      q_cyl / dz_mag
    }
    ue_arr.push(speed)
    cp_arr.push(1.0 - speed * speed)
  }
  // Compute exact quarter-chord pitching moment by high-order conformal contour quadrature
  // on the normalized airfoil (exponentially convergent on analytic closed contour).
  let cos_c = chord_dx / chord
  let sin_c = chord_dy / chord
  let mut cm_q = 0.0
  let nq = 2000
  let xs : Array[Double] = []
  let ys : Array[Double] = []
  let cps : Array[Double] = []
  for k in 0..<=nq {
    let th = -beta + 2.0 * pi * k.to_double() / nq.to_double()
    let zr = mu_x + radius * @math.cos(th)
    let zi = mu_y + radius * @math.sin(th)
    let denom = zr * zr + zi * zi
    let x_raw = zr + a * a * zr / denom
    let y_raw = zi - a * a * zi / denom
    let rx = x_raw - le_x
    let ry = y_raw - le_y
    xs.push((rx * cos_c + ry * sin_c) / chord)
    ys.push((-rx * sin_c + ry * cos_c) / chord)
    let speed = if k == 0 || k == nq {
      a / radius * @math.cos(alpha_eff + beta).abs()
    } else {
      let z2_r = zr * zr - zi * zi
      let z2_i = 2.0 * zr * zi
      let (inv_r, inv_i) = cdiv(a * a, 0.0, z2_r, z2_i)
      let dz_mag = hypot2(1.0 - inv_r, -inv_i)
      2.0 *
      (@math.sin(th - alpha_eff) + @math.sin(alpha_eff + beta)).abs() /
      dz_mag
    }
    cps.push(1.0 - speed * speed)
  }
  for k in 0..<nq {
    let xm = 0.5 * (xs[k] + xs[k + 1])
    let ym = 0.5 * (ys[k] + ys[k + 1])
    let dx = xs[k + 1] - xs[k]
    let dy = ys[k + 1] - ys[k]
    let cpm = 0.5 * (cps[k] + cps[k + 1])
    // Outward normal on CCW contour is (dy, -dx), so fluid pressure force is
    // dFx = -cp * dy, dFy = +cp * dx. Standard nose-up (CW) moment about (0.25, 0) is
    // dM = -((xm - 0.25) * dFy - ym * dFx) = -cp * ((xm - 0.25) * dx + ym * dy).
    cm_q -= cpm * ((xm - 0.25) * dx + ym * dy)
  }
  { cl, cm_quarter_chord: cm_q, points: foil.points, ue: ue_arr, cp: cp_arr, }
}

///|
/// Cosine-clustered arc-length repaneling of an arbitrary airfoil to `n_panels` panels.
/// Preserves leading-edge and trailing-edge resolution cleanly.
pub fn Airfoil::repanel_cosine(
  self : Airfoil,
  n_panels : Int32,
) -> Airfoil raise AirfoilError {
  if n_panels < 16 || n_panels > 1000 {
    raise InvalidParameter("n_panels must be in [16, 1000]")
  }
  if self.points.length() < 6 {
    raise GeometryError("cannot repanel airfoil with fewer than 6 points")
  }
  let (upper, lower) = split_surfaces_le_to_te(self)
  fn sample_surface(surf : Array[Point2D], count : Int32) -> Array[Point2D] {
    let m = surf.length()
    let arc : Array[Double] = [0.0]
    for i in 1..<m {
      let ds = hypot2(surf[i].x - surf[i - 1].x, surf[i].y - surf[i - 1].y)
      arc.push(arc[i - 1] + ds)
    }
    let total = arc[m - 1]
    let out : Array[Point2D] = []
    for k in 0..<=count {
      let beta = pi * k.to_double() / count.to_double()
      let target = 0.5 * (1.0 - @math.cos(beta)) * total
      let mut idx = 0
      while idx + 1 < m - 1 && arc[idx + 1] < target {
        idx += 1
      }
      let seg = arc[idx + 1] - arc[idx]
      let t = if seg <= 1.0e-15 { 0.0 } else { (target - arc[idx]) / seg }
      out.push({
        x: surf[idx].x + t * (surf[idx + 1].x - surf[idx].x),
        y: surf[idx].y + t * (surf[idx + 1].y - surf[idx].y),
      })
    }
    out
  }
  let half = n_panels / 2
  let nu = sample_surface(upper, half)
  let nl = sample_surface(lower, n_panels - half)
  let pts : Array[Point2D] = []
  let mut i = half
  while i >= 0 {
    pts.push(nu[i])
    i -= 1
  }
  for j in 1..<nl.length() {
    pts.push(nl[j])
  }
  { name: self.name, points: pts, }
}

///|
/// Scale an airfoil's thickness and/or camber independently while preserving chord `[0, 1]`.
pub fn Airfoil::scale_thickness_camber(
  self : Airfoil,
  thickness_scale~ : Double = 1.0,
  camber_scale~ : Double = 1.0,
) -> Airfoil raise AirfoilError {
  if !is_finite(thickness_scale) ||
    thickness_scale <= 0.0 ||
    thickness_scale > 5.0 {
    raise InvalidParameter("thickness_scale must lie in (0, 5]")
  }
  if !is_finite(camber_scale) || camber_scale < -5.0 || camber_scale > 5.0 {
    raise InvalidParameter("camber_scale must lie in [-5, 5]")
  }
  let norm = self.normalize_chord()
  let (upper, lower) = split_surfaces_le_to_te(norm)
  let new_u : Array[Point2D] = []
  let new_l : Array[Point2D] = []
  for p in upper {
    let yl = interp_surface_y(lower, p.x)
    let yc = 0.5 * (p.y + yl)
    let yt = 0.5 * (p.y - yl)
    new_u.push({ x: p.x, y: camber_scale * yc + thickness_scale * yt, })
  }
  for p in lower {
    let yu = interp_surface_y(upper, p.x)
    let yc = 0.5 * (yu + p.y)
    let yt = 0.5 * (yu - p.y)
    new_l.push({ x: p.x, y: camber_scale * yc - thickness_scale * yt, })
  }
  let pts : Array[Point2D] = []
  let mut i = new_u.length() - 1
  while i >= 0 {
    pts.push(new_u[i])
    i -= 1
  }
  for j in 1..<new_l.length() {
    pts.push(new_l[j])
  }
  { name: self.name + " (scaled)", points: pts, }
}

///|
/// Deflect a plain trailing-edge flap about `(hinge_x, hinge_y)` by `deflection_deg`
/// (positive downward deflection increases lift). `hinge_y_frac` interpolates between
/// lower surface (`0.0`) and upper surface (`1.0`); `0.5` places the hinge on the camber line.
pub fn Airfoil::deflect_flap(
  self : Airfoil,
  hinge_x : Double,
  deflection_deg : Double,
  hinge_y_frac~ : Double = 0.5,
) -> Airfoil raise AirfoilError {
  if !is_finite(hinge_x) || hinge_x <= 0.1 || hinge_x >= 0.95 {
    raise InvalidParameter("hinge_x must lie in (0.1, 0.95)")
  }
  if !is_finite(deflection_deg) || deflection_deg.abs() > 35.0 {
    raise InvalidParameter("deflection_deg must lie in [-35, 35]")
  }
  if !is_finite(hinge_y_frac) || hinge_y_frac < 0.0 || hinge_y_frac > 1.0 {
    raise InvalidParameter("hinge_y_frac must lie in [0.0, 1.0]")
  }
  let norm = self.normalize_chord()
  let (upper, lower) = split_surfaces_le_to_te(norm)
  let yu_h = interp_surface_y(upper, hinge_x)
  let yl_h = interp_surface_y(lower, hinge_x)
  let hinge_y = yl_h + hinge_y_frac * (yu_h - yl_h)
  // Smooth hinge transition half-width to avoid self-intersection on the compression side.
  let blend_w = max_double(0.03, 0.002 * deflection_deg.abs())
  let delta = deg_to_rad(deflection_deg)
  let rotated : Array[Point2D] = []
  for p in norm.points {
    if p.x <= hinge_x - blend_w {
      rotated.push(p)
    } else {
      let frac = if p.x >= hinge_x + blend_w {
        1.0
      } else {
        let u = (p.x - (hinge_x - blend_w)) / (2.0 * blend_w)
        // C1 smoothstep 3u^2 - 2u^3
        u * u * (3.0 - 2.0 * u)
      }
      // Positive deflection rotates trailing edge DOWN (clockwise -> angle = -delta * frac)
      let ang = -delta * frac
      let ca = @math.cos(ang)
      let sa = @math.sin(ang)
      let dx = p.x - hinge_x
      let dy = p.y - hinge_y
      rotated.push({
        x: hinge_x + dx * ca - dy * sa,
        y: hinge_y + dx * sa + dy * ca,
      })
    }
  }
  {
    name: self.name + " flap(" + fmt_fixed(deflection_deg, 1) + "deg)",
    points: rotated,
  }
}

///|
/// Linearly interpolate y(x) on a surface polyline whose x-coordinates increase monotonically.
fn interp_surface_y(pts : Array[Point2D], x_query : Double) -> Double {
  let n = pts.length()
  if n == 0 {
    return 0.0
  }
  if x_query <= pts[0].x {
    return pts[0].y
  }
  if x_query >= pts[n - 1].x {
    return pts[n - 1].y
  }
  for i in 0..<(n - 1) {
    let a = pts[i]
    let b = pts[i + 1]
    if x_query >= a.x && x_query <= b.x {
      let dx = b.x - a.x
      if dx.abs() <= 1.0e-15 {
        return 0.5 * (a.y + b.y)
      }
      let t = (x_query - a.x) / dx
      return a.y + t * (b.y - a.y)
    }
  }
  pts[n - 1].y
}

///|
/// Compute the circumradius of three 2D points (returns 0.0 if collinear).
fn circumradius(a : Point2D, b : Point2D, c : Point2D) -> Double {
  let ab = hypot2(b.x - a.x, b.y - a.y)
  let bc = hypot2(c.x - b.x, c.y - b.y)
  let ca = hypot2(a.x - c.x, a.y - c.y)
  let area2 = ((b.x - a.x) * (c.y - a.y) - (b.y - a.y) * (c.x - a.x)).abs()
  if area2 <= 1.0e-18 {
    0.0
  } else {
    ab * bc * ca / (2.0 * area2)
  }
}

///|
/// Orientation cross product (b - a) x (c - a).
fn cross2(a : Point2D, b : Point2D, c : Point2D) -> Double {
  (b.x - a.x) * (c.y - a.y) - (b.y - a.y) * (c.x - a.x)
}

///|
/// Test strict interior intersection between two line segments (p1-p2) and (q1-q2).
fn segments_properly_intersect(
  p1 : Point2D,
  p2 : Point2D,
  q1 : Point2D,
  q2 : Point2D,
) -> Bool {
  let d1 = cross2(p1, p2, q1)
  let d2 = cross2(p1, p2, q2)
  let d3 = cross2(q1, q2, p1)
  let d4 = cross2(q1, q2, p2)
  ((d1 > 1.0e-14 && d2 < -1.0e-14) || (d1 < -1.0e-14 && d2 > 1.0e-14)) &&
  ((d3 > 1.0e-14 && d4 < -1.0e-14) || (d3 < -1.0e-14 && d4 > 1.0e-14))
}

///|
/// Split an airfoil into upper and lower surfaces, both ordered from LE to TE.
fn split_surfaces_le_to_te(
  airfoil : Airfoil,
) -> (Array[Point2D], Array[Point2D]) {
  let le = leading_edge_index(airfoil.points)
  let upper : Array[Point2D] = []
  let mut i = le
  while i >= 0 {
    upper.push(airfoil.points[i])
    i -= 1
  }
  let lower : Array[Point2D] = []
  for j in le..<airfoil.points.length() {
    lower.push(airfoil.points[j])
  }
  (upper, lower)
}

///|
/// Normalize an airfoil so the leading edge sits at `(0, 0)`, the trailing edge midpoint
/// sits at `(1, 0)`, and the contour is oriented counter-clockwise with unit chord.
pub fn Airfoil::normalize_chord(self : Airfoil) -> Airfoil raise AirfoilError {
  let n = self.points.length()
  if n < 6 {
    raise GeometryError("cannot normalize airfoil with fewer than 6 points")
  }
  let le_idx = leading_edge_index(self.points)
  let le = self.points[le_idx]
  let te_u = self.points[0]
  let te_l = self.points[n - 1]
  let te_x = 0.5 * (te_u.x + te_l.x)
  let te_y = 0.5 * (te_u.y + te_l.y)
  let dx = te_x - le.x
  let dy = te_y - le.y
  let chord = hypot2(dx, dy)
  if chord <= 1.0e-12 || !is_finite(chord) {
    raise GeometryError("degenerate zero-length chord")
  }
  let cos_t = dx / chord
  let sin_t = dy / chord
  let norm : Array[Point2D] = []
  for p in self.points {
    let rx = p.x - le.x
    let ry = p.y - le.y
    let nx = (rx * cos_t + ry * sin_t) / chord
    let ny = (-rx * sin_t + ry * cos_t) / chord
    norm.push({ x: nx, y: ny, })
  }
  if signed_polygon_area(norm) < 0.0 {
    let rev : Array[Point2D] = []
    let mut i = norm.length() - 1
    while i >= 0 {
      rev.push(norm[i])
      i -= 1
    }
    { name: self.name, points: rev, }
  } else {
    { name: self.name, points: norm, }
  }
}

///|
/// Compute comprehensive geometric metrics for an airfoil contour.
pub fn Airfoil::metrics(self : Airfoil) -> AirfoilMetrics raise AirfoilError {
  let n = self.points.length()
  if n < 6 {
    raise GeometryError("airfoil requires at least 6 points to compute metrics")
  }
  let le_idx = leading_edge_index(self.points)
  let le = self.points[le_idx]
  let te_u = self.points[0]
  let te_l = self.points[n - 1]
  let te_mid_x = 0.5 * (te_u.x + te_l.x)
  let te_mid_y = 0.5 * (te_u.y + te_l.y)
  let chord = hypot2(te_mid_x - le.x, te_mid_y - le.y)
  if chord <= 1.0e-12 || !is_finite(chord) {
    raise GeometryError("degenerate chord length")
  }
  let (upper, lower) = split_surfaces_le_to_te(self)
  // Sample thickness and camber along 400 chordwise stations.
  let mut max_t = 0.0
  let mut max_t_x = 0.0
  let mut max_c = 0.0
  let mut max_c_x = 0.0
  let x_min = le.x
  let x_max = te_mid_x
  let samples = 400
  for k in 0..<=samples {
    let frac = k.to_double() / samples.to_double()
    let x = x_min + frac * (x_max - x_min)
    let yu = interp_surface_y(upper, x)
    let yl = interp_surface_y(lower, x)
    let t = (yu - yl) / chord
    let c = 0.5 * (yu + yl) / chord
    if t > max_t {
      max_t = t
      max_t_x = frac
    }
    if c.abs() > max_c.abs() {
      max_c = c
      max_c_x = frac
    }
  }
  // Leading-edge radius via 3-point circumcircle around LE node.
  let le_r = if le_idx > 0 && le_idx + 1 < n {
    circumradius(
      self.points[le_idx - 1],
      self.points[le_idx],
      self.points[le_idx + 1],
    ) /
    chord
  } else {
    0.0
  }
  // Trailing-edge gap and wedge angle.
  let te_gap = hypot2(te_u.x - te_l.x, te_u.y - te_l.y)
  let tu_dx = self.points[0].x - self.points[1].x
  let tu_dy = self.points[0].y - self.points[1].y
  let tl_dx = self.points[n - 1].x - self.points[n - 2].x
  let tl_dy = self.points[n - 1].y - self.points[n - 2].y
  let angle_u = @math.atan2(tu_dy, tu_dx)
  let angle_l = @math.atan2(tl_dy, tl_dx)
  let te_wedge = rad_to_deg((angle_l - angle_u).abs())
  // Panel lengths
  let mut min_len = 1.0e300
  let mut max_len = 0.0
  for i in 0..<(n - 1) {
    let ds = hypot2(
      self.points[i + 1].x - self.points[i].x,
      self.points[i + 1].y - self.points[i].y,
    )
    if ds < min_len {
      min_len = ds
    }
    if ds > max_len {
      max_len = ds
    }
  }
  let area = signed_polygon_area(self.points)
  {
    name: self.name,
    point_count: n,
    panel_count: n - 1,
    chord,
    max_thickness: max_t,
    max_thickness_x: max_t_x,
    max_camber: max_c,
    max_camber_x: max_c_x,
    leading_edge_radius: le_r,
    trailing_edge_gap: te_gap,
    trailing_edge_angle_deg: te_wedge,
    enclosed_area: area,
    is_closed: te_gap <= 1.0e-7 * chord,
    min_panel_length: min_len,
    max_panel_length: max_len,
  }
}

///|
/// Run comprehensive geometric preflight validation before aerodynamic solving.
pub fn Airfoil::validate(self : Airfoil) -> ValidationReport {
  let issues : Array[ValidationIssue] = []
  let n = self.points.length()
  if n < 6 {
    issues.push({
      code: "TOO_FEW_POINTS",
      severity: "error",
      message: "airfoil must contain at least 6 points, got " + n.to_string(),
    })
    return { valid: false, issues, metrics: None, }
  }
  for i, p in self.points {
    if !is_finite(p.x) || !is_finite(p.y) {
      issues.push({
        code: "NON_FINITE_COORD",
        severity: "error",
        message: "non-finite coordinate at index " + i.to_string(),
      })
    }
  }
  if !issues.is_empty() {
    return { valid: false, issues, metrics: None, }
  }
  // Check zero-length panels.
  for i in 0..<(n - 1) {
    let ds = hypot2(
      self.points[i + 1].x - self.points[i].x,
      self.points[i + 1].y - self.points[i].y,
    )
    if ds <= 1.0e-12 {
      issues.push({
        code: "ZERO_LENGTH_PANEL",
        severity: "error",
        message: "degenerate zero-length panel between nodes " +
        i.to_string() +
        " and " +
        (i + 1).to_string(),
      })
    }
  }
  // Check orientation and non-zero enclosed area.
  let area = signed_polygon_area(self.points)
  if area <= 1.0e-10 {
    issues.push({
      code: "INVALID_ORIENTATION_OR_AREA",
      severity: "error",
      message: "contour must have positive CCW enclosed area, got " +
      area.to_string(),
    })
  }
  // Check self-intersection among non-adjacent panels.
  let m = n - 1
  let mut found_cross = false
  for i in 0..<m {
    if found_cross {
      break
    }
    for j in (i + 2)..<m {
      if i == 0 && j == m - 1 {
        continue
      }
      if segments_properly_intersect(
          self.points[i],
          self.points[i + 1],
          self.points[j],
          self.points[j + 1],
        ) {
        issues.push({
          code: "SELF_INTERSECTION",
          severity: "error",
          message: "panels " +
          i.to_string() +
          " and " +
          j.to_string() +
          " intersect",
        })
        found_cross = true
        break
      }
    }
  }
  let metrics_opt : AirfoilMetrics? = Some(self.metrics()) catch { _ => None }
  if metrics_opt is Some(met) {
    if met.panel_count < 20 {
      issues.push({
        code: "COARSE_PANELING",
        severity: "warning",
        message: "fewer than 20 panels may yield low aerodynamic accuracy",
      })
    }
    if met.trailing_edge_gap > 0.05 * met.chord {
      issues.push({
        code: "LARGE_TE_GAP",
        severity: "warning",
        message: "trailing-edge gap exceeds 5% chord",
      })
    }
  }
  let has_error = issues.iter().any(it => it.severity == "error")
  { valid: !has_error, issues, metrics: metrics_opt, }
}

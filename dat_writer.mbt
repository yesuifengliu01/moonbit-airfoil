///|
/// Format a finite floating-point number with fixed decimal digits (for DAT/XFOIL/SVG export).
fn fmt_fixed(val : Double, decimals : Int32) -> String {
  if !is_finite(val) {
    return "0.0"
  }
  let scale = @math.pow(10.0, decimals.to_double())
  let rounded = (val * scale).round()
  let neg = rounded < 0.0
  let abs_int = rounded.abs().to_int64()
  let factor = scale.to_int64()
  let int_part = abs_int / factor
  let frac_part = abs_int % factor
  let buf = StringBuilder()
  if neg && abs_int != 0L {
    buf.write_char('-')
  }
  buf.write_string(int_part.to_string())
  if decimals > 0 {
    buf.write_char('.')
    let frac_str = frac_part.to_string()
    let pad = decimals - frac_str.length()
    for _ in 0..<pad {
      buf.write_char('0')
    }
    buf.write_string(frac_str)
  }
  buf.to_string()
}

///|
/// Right-align a string to a minimum field width using ASCII spaces.
fn pad_left(text : String, width : Int32) -> String {
  let pad = width - text.length()
  if pad <= 0 {
    return text
  }
  let buf = StringBuilder()
  for _ in 0..<pad {
    buf.write_char(' ')
  }
  buf.write_string(text)
  buf.to_string()
}

///|
/// Serialize an airfoil to standard Selig `.dat` format (TE -> upper -> LE -> lower -> TE).
pub fn Airfoil::to_selig_dat(self : Airfoil, decimals~ : Int32 = 6) -> String {
  let buf = StringBuilder()
  buf.write_string(self.name)
  buf.write_char('\n')
  for p in self.points {
    buf.write_string(pad_left(fmt_fixed(p.x, decimals), decimals + 4))
    buf.write_string("  ")
    buf.write_string(pad_left(fmt_fixed(p.y, decimals), decimals + 4))
    buf.write_char('\n')
  }
  buf.to_string()
}

///|
/// Find the index of the leading-edge node (point farthest from the trailing-edge midpoint).
/// This chord-line definition is strictly invariant under rigid translation, scaling, and rotation.
fn leading_edge_index(points : Array[Point2D]) -> Int32 {
  let n = points.length()
  let te_x = 0.5 * (points[0].x + points[n - 1].x)
  let te_y = 0.5 * (points[0].y + points[n - 1].y)
  let mut best = 0
  let mut max_d2 = -1.0
  for i in 0..<n {
    let dx = points[i].x - te_x
    let dy = points[i].y - te_y
    let d2 = dx * dx + dy * dy
    if d2 > max_d2 {
      max_d2 = d2
      best = i
    }
  }
  best
}

///|
/// Serialize an airfoil to standard Lednicer `.dat` format (header counts + upper LE->TE + lower LE->TE).
pub fn Airfoil::to_lednicer_dat(
  self : Airfoil,
  decimals~ : Int32 = 6,
) -> String {
  let le = leading_edge_index(self.points)
  let nu = le + 1
  let nl = self.points.length() - le
  let buf = StringBuilder()
  buf.write_string(self.name)
  buf.write_char('\n')
  buf.write_string(pad_left(fmt_fixed(nu.to_double(), 1), 8))
  buf.write_string("  ")
  buf.write_string(pad_left(fmt_fixed(nl.to_double(), 1), 8))
  buf.write_string("\n\n")
  // Upper surface from LE (index le) to TE (index 0)
  let mut i = le
  while i >= 0 {
    let p = self.points[i]
    buf.write_string(pad_left(fmt_fixed(p.x, decimals), decimals + 4))
    buf.write_string("  ")
    buf.write_string(pad_left(fmt_fixed(p.y, decimals), decimals + 4))
    buf.write_char('\n')
    i -= 1
  }
  buf.write_char('\n')
  // Lower surface from LE (index le) to TE (index n-1)
  for j in le..<self.points.length() {
    let p = self.points[j]
    buf.write_string(pad_left(fmt_fixed(p.x, decimals), decimals + 4))
    buf.write_string("  ")
    buf.write_string(pad_left(fmt_fixed(p.y, decimals), decimals + 4))
    buf.write_char('\n')
  }
  buf.to_string()
}

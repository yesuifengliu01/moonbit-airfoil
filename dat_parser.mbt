///|
/// Strip at most one leading UTF-8 BOM (U+FEFF) from an input string.
fn strip_single_bom(text : String) -> String {
  if text.length() > 0 && text.code_unit_at(0) == 0xFEFF {
    text[1:].to_owned()
  } else {
    text
  }
}

///|
/// Split a string into lines, stripping trailing '\r' from CRLF endings.
fn split_lines(text : String) -> Array[String] {
  let lines : Array[String] = []
  let buf = StringBuilder()
  for ch in text.to_array() {
    if ch == '\n' {
      lines.push(buf.to_string())
      buf.reset()
    } else if ch != '\r' {
      buf.write_char(ch)
    }
  }
  lines.push(buf.to_string())
  lines
}

///|
/// Split a line by ASCII whitespace, ignoring anything after '#' or '!'.
fn split_tokens(line : String) -> Array[String] {
  let out : Array[String] = []
  let buf = StringBuilder()
  for ch in line.to_array() {
    if ch == '#' || ch == '!' {
      break
    }
    if ch == ' ' || ch == '\t' {
      let tok = buf.to_string()
      if !tok.is_empty() {
        out.push(tok)
        buf.reset()
      }
    } else {
      buf.write_char(ch)
    }
  }
  let tail = buf.to_string()
  if !tail.is_empty() {
    out.push(tail)
  }
  out
}

///|
/// Trim leading/trailing ASCII whitespace from a string.
fn trim_ascii(s : String) -> String {
  let chars = s.to_array()
  let mut lo = 0
  let mut hi = chars.length()
  while lo < hi && (chars[lo] == ' ' || chars[lo] == '\t') {
    lo += 1
  }
  while hi > lo && (chars[hi - 1] == ' ' || chars[hi - 1] == '\t') {
    hi -= 1
  }
  let buf = StringBuilder()
  for i in lo..<hi {
    buf.write_char(chars[i])
  }
  buf.to_string()
}

///|
/// Try parsing a strict finite Double token (rejects NaN/Inf).
fn try_parse_double(token : String) -> Double? {
  let lower = token.to_lower()
  if lower == "nan" ||
    lower == "+nan" ||
    lower == "-nan" ||
    lower == "inf" ||
    lower == "+inf" ||
    lower == "-inf" ||
    lower == "infinity" ||
    lower == "+infinity" ||
    lower == "-infinity" {
    return None
  }
  let parsed = @string.parse_double(token) catch { _ => return None }
  if is_finite(parsed) {
    Some(parsed)
  } else {
    None
  }
}

///|
/// Try parsing a line as a pair of finite coordinates `(x, y)`.
fn try_parse_pair(tokens : Array[String]) -> (Double, Double)? {
  if tokens.length() != 2 {
    return None
  }
  match (try_parse_double(tokens[0]), try_parse_double(tokens[1])) {
    (Some(x), Some(y)) => Some((x, y))
    _ => None
  }
}

///|
/// Check whether a value is a positive integer count (used in Lednicer header lines).
fn is_positive_integer_count(x : Double) -> Int32? {
  if !is_finite(x) || x < 2.0 || x > 50000.0 {
    return None
  }
  let rounded = x.round()
  if (x - rounded).abs() <= 1.0e-9 {
    Some(rounded.to_int())
  } else {
    None
  }
}

///|
/// Compute the signed area of a closed polygon via the Shoelace formula.
/// Positive area indicates counter-clockwise ordering (standard Selig convention:
/// upper TE -> upper surface -> LE -> lower surface -> lower TE).
fn signed_polygon_area(pts : Array[Point2D]) -> Double {
  let n = pts.length()
  if n < 3 {
    return 0.0
  }
  let mut sum = 0.0
  for i in 0..<n {
    let a = pts[i]
    let b = pts[(i + 1) % n]
    sum += a.x * b.y - b.x * a.y
  }
  0.5 * sum
}

///|
/// Remove consecutive duplicate points within tolerance `eps` (preserving distinct TE endpoints).
fn dedup_consecutive(pts : Array[Point2D], eps : Double) -> Array[Point2D] {
  let out : Array[Point2D] = []
  for p in pts {
    if out.is_empty() {
      out.push(p)
    } else {
      let prev = out[out.length() - 1]
      if hypot2(p.x - prev.x, p.y - prev.y) > eps {
        out.push(p)
      }
    }
  }
  out
}

///|
/// Parse an airfoil coordinate file in either Selig or Lednicer `.dat` format.
/// Automatically detects format, strips a single optional UTF-8 BOM, normalizes
/// contour orientation to counter-clockwise Selig order (TE -> upper -> LE -> lower -> TE),
/// and reports 1-based line numbers on malformed inputs.
pub fn Airfoil::from_dat(
  text : String,
) -> (Airfoil, DatFormat) raise AirfoilError {
  let clean = strip_single_bom(text)
  let raw_lines = split_lines(clean)
  // Collect non-empty non-comment lines with 1-based line numbers.
  let entries : Array[(Int32, String, Array[String])] = []
  for idx, raw in raw_lines {
    let toks = split_tokens(raw)
    if !toks.is_empty() {
      entries.push((idx + 1, trim_ascii(raw), toks))
    }
  }
  if entries.is_empty() {
    raise ParseError(1, "empty airfoil coordinate file")
  }
  // Check if first non-empty line is a header title or already coordinate data.
  let mut name = "Untitled"
  let mut start_idx = 0
  match try_parse_pair(entries[0].2) {
    None => {
      name = entries[0].1
      start_idx = 1
    }
    Some(_) => ()
  }
  if start_idx >= entries.length() {
    raise ParseError(
      entries[0].0,
      "missing airfoil coordinate pairs after header",
    )
  }
  // Detect Lednicer header: a pair of positive integer counts >= 2 whose sum matches remaining rows.
  let remaining = entries.length() - start_idx - 1
  let mut is_lednicer = false
  let mut nu = 0
  let mut nl = 0
  if try_parse_pair(entries[start_idx].2) is Some((a, b)) {
    match (is_positive_integer_count(a), is_positive_integer_count(b)) {
      (Some(ca), Some(cb)) =>
        if ca + cb == remaining && a > 1.5 && b > 1.5 {
          is_lednicer = true
          nu = ca
          nl = cb
          start_idx += 1
        }
      _ => ()
    }
  }
  let parsed : Array[Point2D] = []
  for i in start_idx..<entries.length() {
    let (line_no, _, toks) = entries[i]
    match try_parse_pair(toks) {
      Some((x, y)) => parsed.push({ x, y, })
      None =>
        raise ParseError(
          line_no, "expected two finite numeric coordinates (x y)",
        )
    }
  }
  if is_lednicer {
    if parsed.length() != nu + nl {
      raise ParseError(
        entries[start_idx - 1].0,
        "Lednicer point count mismatch: expected " +
        (nu + nl).to_string() +
        ", got " +
        parsed.length().to_string(),
      )
    }
    // Lednicer stores upper surface LE->TE, then lower surface LE->TE.
    // Convert to Selig CCW order: upper TE->LE, then lower LE->TE (avoiding duplicate LE).
    let combined : Array[Point2D] = []
    let mut i = nu - 1
    while i >= 0 {
      combined.push(parsed[i])
      i -= 1
    }
    for j in 0..<nl {
      let pt = parsed[nu + j]
      if j == 0 && !combined.is_empty() {
        let le = combined[combined.length() - 1]
        if hypot2(pt.x - le.x, pt.y - le.y) <= 1.0e-12 {
          continue
        }
      }
      combined.push(pt)
    }
    let pts = dedup_consecutive(combined, 1.0e-12)
    if pts.length() < 6 {
      raise GeometryError("airfoil requires at least 6 distinct points")
    }
    let oriented = if signed_polygon_area(pts) < 0.0 {
      let rev : Array[Point2D] = []
      let mut k = pts.length() - 1
      while k >= 0 {
        rev.push(pts[k])
        k -= 1
      }
      rev
    } else {
      pts
    }
    ({ name, points: oriented, }, Lednicer)
  } else {
    let pts = dedup_consecutive(parsed, 1.0e-12)
    if pts.length() < 6 {
      raise GeometryError("airfoil requires at least 6 distinct points")
    }
    let oriented = if signed_polygon_area(pts) < 0.0 {
      let rev : Array[Point2D] = []
      let mut k = pts.length() - 1
      while k >= 0 {
        rev.push(pts[k])
        k -= 1
      }
      rev
    } else {
      pts
    }
    ({ name, points: oriented, }, Selig)
  }
}

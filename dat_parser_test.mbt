///|
test "parse Selig .dat with BOM, comments, CRLF and round-trip cleanly" {
  let selig = "\u{FEFF}Diamond Test\r\n# comment line\r\n1.000000 0.000000\r\n0.500000 0.100000\r\n0.150000 0.060000\r\n0.000000 0.000000\r\n0.150000 -0.060000\r\n0.500000 -0.100000\r\n1.000000 0.000000\r\n"
  let (foil, fmt) = @airfoil.Airfoil::from_dat(selig)
  assert_eq(fmt, Selig)
  assert_eq(foil.name, "Diamond Test")
  assert_eq(foil.points.length(), 7)
  let m = foil.metrics()
  assert_true((m.chord - 1.0).abs() < 1.0e-12)
  assert_true((m.max_thickness - 0.20).abs() < 1.0e-6)
  assert_true(m.max_camber.abs() < 1.0e-12)
  assert_true(m.is_closed)
  // Round-trip Selig
  let written = foil.to_selig_dat(decimals=6)
  let (reparsed, fmt2) = @airfoil.Airfoil::from_dat(written)
  assert_eq(fmt2, Selig)
  assert_eq(reparsed.points.length(), foil.points.length())
  for i in 0..<foil.points.length() {
    assert_true((reparsed.points[i].x - foil.points[i].x).abs() < 1.0e-6)
    assert_true((reparsed.points[i].y - foil.points[i].y).abs() < 1.0e-6)
  }
}

///|
test "parse Lednicer .dat and convert to canonical Selig CCW order" {
  let led =
    #|Lednicer Diamond
    #|  4.0  4.0
    #|
    #|0.000000  0.000000
    #|0.150000  0.060000
    #|0.500000  0.100000
    #|1.000000  0.000000
    #|
    #|0.000000  0.000000
    #|0.150000 -0.060000
    #|0.500000 -0.100000
    #|1.000000  0.000000
  let (foil, fmt) = @airfoil.Airfoil::from_dat(led)
  assert_eq(fmt, Lednicer)
  assert_eq(foil.name, "Lednicer Diamond")
  assert_eq(foil.points.length(), 7)
  // First point is upper TE (1, 0), midpoint index 3 is LE (0, 0), last is lower TE (1, 0)
  assert_true((foil.points[0].x - 1.0).abs() < 1.0e-12)
  assert_true(foil.points[3].x.abs() < 1.0e-12)
  assert_true(foil.points[1].y > 0.0)
  assert_true(foil.points[5].y < 0.0)
  // Round-trip via to_lednicer_dat
  let out = foil.to_lednicer_dat(decimals=6)
  let (rt, fmt_rt) = @airfoil.Airfoil::from_dat(out)
  assert_eq(fmt_rt, Lednicer)
  assert_eq(rt.points.length(), 7)
}

///|
test "parse rejects NaN with exact 1-based line number and detects self-intersection" {
  let bad = "BadFoil\n1.0 0.0\n0.5 NaN\n0.0 0.0\n"
  let mut caught_line = -1
  try {
    let _ = @airfoil.Airfoil::from_dat(bad)
  } catch {
    ParseError(line, _) => caught_line = line
    _ => ()
  }
  assert_eq(caught_line, 3)

  // Bowtie self-intersecting polygon
  let bowtie : @airfoil.Airfoil = {
    name: "Bowtie",
    points: [
      { x: 1.0, y: 0.0, },
      { x: 0.5, y: 0.1, },
      { x: 0.0, y: 0.0, },
      { x: 0.5, y: 0.2, },
      { x: 0.7, y: -0.1, },
      { x: 1.0, y: 0.0, },
    ],
  }
  let rep = bowtie.validate()
  assert_true(!rep.valid)
  assert_true(rep.issues.iter().any(it => it.code == "SELF_INTERSECTION"))
}

///|
/// Escape XML/HTML special characters for safe SVG and HTML text rendering.
fn xml_escape(text : String) -> String {
  let buf = StringBuilder()
  for ch in text.to_array() {
    match ch {
      '&' => buf.write_string("&amp;")
      '<' => buf.write_string("&lt;")
      '>' => buf.write_string("&gt;")
      '"' => buf.write_string("&quot;")
      '\'' => buf.write_string("&#39;")
      _ => buf.write_char(ch)
    }
  }
  buf.to_string()
}

///|
/// Render a dual-panel publication-grade SVG showing:
/// - Top: inverted surface pressure coefficient `-Cp(x/c)` for upper & lower surfaces
/// - Bottom: true-aspect-ratio airfoil contour with stagnation and transition markers.
pub fn render_airfoil_cp_svg(
  airfoil : Airfoil,
  result : AeroResult,
  width~ : Int32 = 880,
  height~ : Int32 = 560,
) -> String {
  let w = width.to_double()
  let h = height.to_double()
  let pad_l = 70.0
  let pad_r = 30.0
  let plot_w = w - pad_l - pad_r
  let cp_top = 56.0
  let cp_h = (h - 110.0) * 0.62
  let cp_bot = cp_top + cp_h
  let geo_top = cp_bot + 34.0
  let geo_h = h - geo_top - 34.0

  // Determine Cp axis range (inverted: most negative Cp at top, +1.2 at bottom)
  let mut cp_min = -1.2
  let mut cp_max = 1.15
  for nd in result.nodes {
    if nd.cp < cp_min {
      cp_min = nd.cp
    }
    if nd.cp > cp_max {
      cp_max = nd.cp
    }
  }
  let cp_lo = (cp_min - 0.25).floor()
  let cp_hi = max_double(1.2, (cp_max + 0.1).ceil())
  fn map_x(xc : Double) -> Double {
    pad_l + clamp_double(xc, -0.05, 1.05) * plot_w
  }
  // Inverted Y: cp_lo (negative suction peak) maps to cp_top; cp_hi (+1.2) maps to cp_bot
  fn map_cp(cp : Double) -> Double {
    cp_top + (cp - cp_lo) / max_double(cp_hi - cp_lo, 1.0e-6) * cp_h
  }

  let buf = StringBuilder()
  buf.write_string(
    "<svg xmlns=\"http://www.w3.org/2000/svg\" viewBox=\"0 0 " +
    width.to_string() +
    " " +
    height.to_string() +
    "\" width=\"" +
    width.to_string() +
    "\" height=\"" +
    height.to_string() +
    "\" style=\"font-family:system-ui,-apple-system,sans-serif;background:#ffffff\">\n",
  )
  // Title & summary bar
  let ld_str = match result.lift_to_drag {
    Some(ld) => "  L/D=" + fmt_fixed(ld, 1)
    None => ""
  }
  let subtitle = "alpha=" +
    fmt_fixed(result.conditions.alpha_deg, 2) +
    " deg  CL=" +
    fmt_fixed(result.cl, 4) +
    "  CD=" +
    fmt_fixed(result.cd, 5) +
    "  CM=" +
    fmt_fixed(result.cm_quarter_chord, 4) +
    ld_str
  buf.write_string(
    "  <text x=\"20\" y=\"26\" font-size=\"16\" font-weight=\"700\" fill=\"#0f172a\">" +
    xml_escape(result.airfoil_name) +
    " — Surface Pressure Distribution (Cp)</text>\n",
  )
  buf.write_string(
    "  <text x=\"20\" y=\"44\" font-size=\"12\" fill=\"#475569\">" +
    xml_escape(subtitle) +
    "</text>\n",
  )

  // Cp plot box & gridlines
  buf.write_string(
    "  <rect x=\"" +
    fmt_fixed(pad_l, 1) +
    "\" y=\"" +
    fmt_fixed(cp_top, 1) +
    "\" width=\"" +
    fmt_fixed(plot_w, 1) +
    "\" height=\"" +
    fmt_fixed(cp_h, 1) +
    "\" fill=\"#f8fafc\" stroke=\"#cbd5e1\" stroke-width=\"1\"/>\n",
  )
  for k in 0..<=5 {
    let xc = k.to_double() * 0.2
    let gx = map_x(xc)
    buf.write_string(
      "  <line x1=\"" +
      fmt_fixed(gx, 1) +
      "\" y1=\"" +
      fmt_fixed(cp_top, 1) +
      "\" x2=\"" +
      fmt_fixed(gx, 1) +
      "\" y2=\"" +
      fmt_fixed(cp_bot, 1) +
      "\" stroke=\"#e2e8f0\" stroke-width=\"1\"/>\n",
    )
    buf.write_string(
      "  <text x=\"" +
      fmt_fixed(gx, 1) +
      "\" y=\"" +
      fmt_fixed(cp_bot + 15.0, 1) +
      "\" text-anchor=\"middle\" font-size=\"11\" fill=\"#64748b\">" +
      fmt_fixed(xc, 1) +
      "</text>\n",
    )
  }
  let y_ticks = 5
  for k in 0..<=y_ticks {
    let cp_v = cp_lo + (cp_hi - cp_lo) * k.to_double() / y_ticks.to_double()
    let gy = map_cp(cp_v)
    let stroke = if cp_v.abs() < 0.05 { "#94a3b8" } else { "#e2e8f0" }
    buf.write_string(
      "  <line x1=\"" +
      fmt_fixed(pad_l, 1) +
      "\" y1=\"" +
      fmt_fixed(gy, 1) +
      "\" x2=\"" +
      fmt_fixed(pad_l + plot_w, 1) +
      "\" y2=\"" +
      fmt_fixed(gy, 1) +
      "\" stroke=\"" +
      stroke +
      "\" stroke-width=\"1\"/>\n",
    )
    buf.write_string(
      "  <text x=\"" +
      fmt_fixed(pad_l - 8.0, 1) +
      "\" y=\"" +
      fmt_fixed(gy + 4.0, 1) +
      "\" text-anchor=\"end\" font-size=\"11\" fill=\"#64748b\">" +
      fmt_fixed(cp_v, 2) +
      "</text>\n",
    )
  }
  // Zero Cp dashed reference
  if cp_lo < 0.0 && cp_hi > 0.0 {
    let y0 = map_cp(0.0)
    buf.write_string(
      "  <line x1=\"" +
      fmt_fixed(pad_l, 1) +
      "\" y1=\"" +
      fmt_fixed(y0, 1) +
      "\" x2=\"" +
      fmt_fixed(pad_l + plot_w, 1) +
      "\" y2=\"" +
      fmt_fixed(y0, 1) +
      "\" stroke=\"#64748b\" stroke-dasharray=\"4,4\" stroke-width=\"1\"/>\n",
    )
  }

  // Split nodes into upper (0..le_idx) and lower (le_idx..m-1)
  let le_idx = leading_edge_index(airfoil.points)
  let up_pts = StringBuilder()
  let mut i = le_idx
  while i >= 0 {
    let nd = result.nodes[i]
    up_pts.write_string(fmt_fixed(map_x(nd.x), 2))
    up_pts.write_char(',')
    up_pts.write_string(fmt_fixed(map_cp(nd.cp), 2))
    up_pts.write_char(' ')
    i -= 1
  }
  let lo_pts = StringBuilder()
  for j in le_idx..<result.nodes.length() {
    let nd = result.nodes[j]
    lo_pts.write_string(fmt_fixed(map_x(nd.x), 2))
    lo_pts.write_char(',')
    lo_pts.write_string(fmt_fixed(map_cp(nd.cp), 2))
    lo_pts.write_char(' ')
  }
  buf.write_string(
    "  <polyline fill=\"none\" stroke=\"#2563eb\" stroke-width=\"2.2\" points=\"" +
    up_pts.to_string() +
    "\"/>\n",
  )
  buf.write_string(
    "  <polyline fill=\"none\" stroke=\"#dc2626\" stroke-width=\"2.0\" points=\"" +
    lo_pts.to_string() +
    "\"/>\n",
  )
  // Legend
  buf.write_string(
    "  <rect x=\"" +
    fmt_fixed(pad_l + plot_w - 150.0, 1) +
    "\" y=\"" +
    fmt_fixed(cp_top + 10.0, 1) +
    "\" width=\"140\" height=\"44\" rx=\"4\" fill=\"#ffffff\" fill-opacity=\"0.9\" stroke=\"#cbd5e1\"/>\n",
  )
  buf.write_string(
    "  <line x1=\"" +
    fmt_fixed(pad_l + plot_w - 140.0, 1) +
    "\" y1=\"" +
    fmt_fixed(cp_top + 24.0, 1) +
    "\" x2=\"" +
    fmt_fixed(pad_l + plot_w - 118.0, 1) +
    "\" y2=\"" +
    fmt_fixed(cp_top + 24.0, 1) +
    "\" stroke=\"#2563eb\" stroke-width=\"2.4\"/>\n",
  )
  buf.write_string(
    "  <text x=\"" +
    fmt_fixed(pad_l + plot_w - 112.0, 1) +
    "\" y=\"" +
    fmt_fixed(cp_top + 28.0, 1) +
    "\" font-size=\"11\" fill=\"#0f172a\">Upper surface</text>\n",
  )
  buf.write_string(
    "  <line x1=\"" +
    fmt_fixed(pad_l + plot_w - 140.0, 1) +
    "\" y1=\"" +
    fmt_fixed(cp_top + 42.0, 1) +
    "\" x2=\"" +
    fmt_fixed(pad_l + plot_w - 118.0, 1) +
    "\" y2=\"" +
    fmt_fixed(cp_top + 42.0, 1) +
    "\" stroke=\"#dc2626\" stroke-width=\"2.2\"/>\n",
  )
  buf.write_string(
    "  <text x=\"" +
    fmt_fixed(pad_l + plot_w - 112.0, 1) +
    "\" y=\"" +
    fmt_fixed(cp_top + 46.0, 1) +
    "\" font-size=\"11\" fill=\"#0f172a\">Lower surface</text>\n",
  )
  // Y-axis label
  buf.write_string(
    "  <text x=\"20\" y=\"" +
    fmt_fixed(cp_top + 0.5 * cp_h, 1) +
    "\" text-anchor=\"middle\" font-size=\"12\" fill=\"#334155\" transform=\"rotate(-90 20 " +
    fmt_fixed(cp_top + 0.5 * cp_h, 1) +
    ")\">Cp (inverted)</text>\n",
  )

  // Bottom panel: true-aspect airfoil silhouette aligned with x/c
  let mut y_min = -0.15
  let mut y_max = 0.15
  for p in airfoil.points {
    if p.y < y_min {
      y_min = p.y
    }
    if p.y > y_max {
      y_max = p.y
    }
  }
  let y_span = max_double(y_max - y_min, 0.25)
  let geo_scale = min_double(plot_w, geo_h / (y_span * 1.15))
  let geo_mid_y = geo_top + 0.5 * geo_h + 0.5 * (y_max + y_min) * geo_scale
  fn map_geo_y(yv : Double) -> Double {
    geo_mid_y - yv * geo_scale
  }
  buf.write_string(
    "  <rect x=\"" +
    fmt_fixed(pad_l, 1) +
    "\" y=\"" +
    fmt_fixed(geo_top, 1) +
    "\" width=\"" +
    fmt_fixed(plot_w, 1) +
    "\" height=\"" +
    fmt_fixed(geo_h, 1) +
    "\" fill=\"#f8fafc\" stroke=\"#cbd5e1\" stroke-width=\"1\"/>\n",
  )
  // Chord line
  buf.write_string(
    "  <line x1=\"" +
    fmt_fixed(map_x(0.0), 1) +
    "\" y1=\"" +
    fmt_fixed(map_geo_y(0.0), 1) +
    "\" x2=\"" +
    fmt_fixed(map_x(1.0), 1) +
    "\" y2=\"" +
    fmt_fixed(map_geo_y(0.0), 1) +
    "\" stroke=\"#94a3b8\" stroke-dasharray=\"3,3\" stroke-width=\"1\"/>\n",
  )
  let poly = StringBuilder()
  for p in airfoil.points {
    poly.write_string(fmt_fixed(map_x(p.x), 2))
    poly.write_char(',')
    poly.write_string(fmt_fixed(map_geo_y(p.y), 2))
    poly.write_char(' ')
  }
  buf.write_string(
    "  <polygon fill=\"#dbeafe\" stroke=\"#1e3a8a\" stroke-width=\"1.8\" points=\"" +
    poly.to_string() +
    "\"/>\n",
  )
  // Stagnation point marker (amber)
  buf.write_string(
    "  <circle cx=\"" +
    fmt_fixed(map_x(result.stagnation_x), 2) +
    "\" cy=\"" +
    fmt_fixed(map_geo_y(result.stagnation_y), 2) +
    "\" r=\"4\" fill=\"#f59e0b\" stroke=\"#78350f\" stroke-width=\"1\"/>\n",
  )
  // Transition markers (green) if viscous
  if result.upper_bl is Some(ub) {
    if ub.transition_x is Some(tx) {
      let mut ty = 0.0
      for st in ub.stations {
        if (st.x - tx).abs() < 1.0e-6 {
          ty = st.y
          break
        }
      }
      buf.write_string(
        "  <circle cx=\"" +
        fmt_fixed(map_x(tx), 2) +
        "\" cy=\"" +
        fmt_fixed(map_geo_y(ty), 2) +
        "\" r=\"4\" fill=\"#16a34a\" stroke=\"#14532d\" stroke-width=\"1\"/>\n",
      )
    }
  }
  if result.lower_bl is Some(lb) {
    if lb.transition_x is Some(tx) {
      let mut ty = 0.0
      for st in lb.stations {
        if (st.x - tx).abs() < 1.0e-6 {
          ty = st.y
          break
        }
      }
      buf.write_string(
        "  <circle cx=\"" +
        fmt_fixed(map_x(tx), 2) +
        "\" cy=\"" +
        fmt_fixed(map_geo_y(ty), 2) +
        "\" r=\"4\" fill=\"#16a34a\" stroke=\"#14532d\" stroke-width=\"1\"/>\n",
      )
    }
  }
  buf.write_string(
    "  <text x=\"" +
    fmt_fixed(pad_l + 0.5 * plot_w, 1) +
    "\" y=\"" +
    fmt_fixed(h - 10.0, 1) +
    "\" text-anchor=\"middle\" font-size=\"12\" fill=\"#334155\">Chord Position x/c (amber = stagnation, green = transition)</text>\n",
  )
  buf.write_string("</svg>\n")
  buf.to_string()
}

///|
/// Render a side-by-side aerodynamic polar SVG showing:
/// - Left panel: lift curve `CL(alpha)`
/// - Right panel: drag polar `CL(CD)` (when viscous) or pitching moment `CM(alpha)` (when inviscid).
pub fn render_polar_svg(
  polar : PolarTable,
  width~ : Int32 = 920,
  height~ : Int32 = 400,
) -> String {
  let w = width.to_double()
  let h = height.to_double()
  let top = 56.0
  let bot = h - 48.0
  let ph = bot - top
  let left1 = 68.0
  let pw = (w - 170.0) * 0.5
  let left2 = left1 + pw + 74.0

  let mut a_min = 0.0
  let mut a_max = 1.0
  let mut cl_min = -0.2
  let mut cl_max = 1.0
  let mut cd_max = 0.02
  if !polar.points.is_empty() {
    a_min = polar.points[0].alpha_deg
    a_max = polar.points[0].alpha_deg
    cl_min = polar.points[0].cl
    cl_max = polar.points[0].cl
    cd_max = 0.005
    for p in polar.points {
      if p.alpha_deg < a_min {
        a_min = p.alpha_deg
      }
      if p.alpha_deg > a_max {
        a_max = p.alpha_deg
      }
      if p.cl < cl_min {
        cl_min = p.cl
      }
      if p.cl > cl_max {
        cl_max = p.cl
      }
      if p.cd > cd_max {
        cd_max = p.cd
      }
    }
  }
  if (a_max - a_min).abs() < 1.0e-6 {
    a_max = a_min + 1.0
  }
  let cl_pad = max_double(0.1 * (cl_max - cl_min), 0.1)
  cl_min = cl_min - cl_pad
  cl_max = cl_max + cl_pad
  cd_max = cd_max * 1.15

  fn mx1(a : Double) -> Double {
    left1 + (a - a_min) / (a_max - a_min) * pw
  }
  fn my_cl(cl : Double) -> Double {
    bot - (cl - cl_min) / max_double(cl_max - cl_min, 1.0e-6) * ph
  }
  fn mx2_cd(cd : Double) -> Double {
    left2 + clamp_double(cd / max_double(cd_max, 1.0e-6), 0.0, 1.0) * pw
  }

  let buf = StringBuilder()
  buf.write_string(
    "<svg xmlns=\"http://www.w3.org/2000/svg\" viewBox=\"0 0 " +
    width.to_string() +
    " " +
    height.to_string() +
    "\" width=\"" +
    width.to_string() +
    "\" height=\"" +
    height.to_string() +
    "\" style=\"font-family:system-ui,-apple-system,sans-serif;background:#ffffff\">\n",
  )
  let head_info = "Re=" +
    fmt_fixed(polar.reynolds / 1.0e6, 2) +
    "e6  M=" +
    fmt_fixed(polar.mach, 2) +
    (match polar.ld_max {
      Some(ld) => "  (L/D)max=" + fmt_fixed(ld, 1)
      None => ""
    })
  buf.write_string(
    "  <text x=\"20\" y=\"26\" font-size=\"16\" font-weight=\"700\" fill=\"#0f172a\">" +
    xml_escape(polar.airfoil_name) +
    " — Aerodynamic Polars</text>\n",
  )
  buf.write_string(
    "  <text x=\"20\" y=\"44\" font-size=\"12\" fill=\"#475569\">" +
    xml_escape(head_info) +
    "</text>\n",
  )

  // Left panel: CL vs alpha
  buf.write_string(
    "  <rect x=\"" +
    fmt_fixed(left1, 1) +
    "\" y=\"" +
    fmt_fixed(top, 1) +
    "\" width=\"" +
    fmt_fixed(pw, 1) +
    "\" height=\"" +
    fmt_fixed(ph, 1) +
    "\" fill=\"#f8fafc\" stroke=\"#cbd5e1\"/>\n",
  )
  for k in 0..<=4 {
    let f = k.to_double() / 4.0
    let av = a_min + f * (a_max - a_min)
    let gx = left1 + f * pw
    buf.write_string(
      "  <line x1=\"" +
      fmt_fixed(gx, 1) +
      "\" y1=\"" +
      fmt_fixed(top, 1) +
      "\" x2=\"" +
      fmt_fixed(gx, 1) +
      "\" y2=\"" +
      fmt_fixed(bot, 1) +
      "\" stroke=\"#e2e8f0\"/>\n",
    )
    buf.write_string(
      "  <text x=\"" +
      fmt_fixed(gx, 1) +
      "\" y=\"" +
      fmt_fixed(bot + 16.0, 1) +
      "\" text-anchor=\"middle\" font-size=\"11\" fill=\"#64748b\">" +
      fmt_fixed(av, 1) +
      "</text>\n",
    )
    let clv = cl_min + f * (cl_max - cl_min)
    let gy = bot - f * ph
    buf.write_string(
      "  <line x1=\"" +
      fmt_fixed(left1, 1) +
      "\" y1=\"" +
      fmt_fixed(gy, 1) +
      "\" x2=\"" +
      fmt_fixed(left1 + pw, 1) +
      "\" y2=\"" +
      fmt_fixed(gy, 1) +
      "\" stroke=\"#e2e8f0\"/>\n",
    )
    buf.write_string(
      "  <text x=\"" +
      fmt_fixed(left1 - 8.0, 1) +
      "\" y=\"" +
      fmt_fixed(gy + 4.0, 1) +
      "\" text-anchor=\"end\" font-size=\"11\" fill=\"#64748b\">" +
      fmt_fixed(clv, 2) +
      "</text>\n",
    )
  }
  let cl_line = StringBuilder()
  for p in polar.points {
    let x = mx1(p.alpha_deg)
    let y = my_cl(p.cl)
    cl_line.write_string(fmt_fixed(x, 2))
    cl_line.write_char(',')
    cl_line.write_string(fmt_fixed(y, 2))
    cl_line.write_char(' ')
  }
  buf.write_string(
    "  <polyline fill=\"none\" stroke=\"#2563eb\" stroke-width=\"2.2\" points=\"" +
    cl_line.to_string() +
    "\"/>\n",
  )
  for p in polar.points {
    buf.write_string(
      "  <circle cx=\"" +
      fmt_fixed(mx1(p.alpha_deg), 2) +
      "\" cy=\"" +
      fmt_fixed(my_cl(p.cl), 2) +
      "\" r=\"3\" fill=\"#1d4ed8\"/>\n",
    )
  }
  buf.write_string(
    "  <text x=\"" +
    fmt_fixed(left1 + 0.5 * pw, 1) +
    "\" y=\"" +
    fmt_fixed(h - 10.0, 1) +
    "\" text-anchor=\"middle\" font-size=\"12\" fill=\"#334155\">Angle of Attack alpha (deg)</text>\n",
  )
  buf.write_string(
    "  <text x=\"18\" y=\"" +
    fmt_fixed(top + 0.5 * ph, 1) +
    "\" text-anchor=\"middle\" font-size=\"12\" fill=\"#334155\" transform=\"rotate(-90 18 " +
    fmt_fixed(top + 0.5 * ph, 1) +
    ")\">Lift Coefficient CL</text>\n",
  )

  // Right panel: CL vs CD (viscous) or CM vs alpha (inviscid)
  buf.write_string(
    "  <rect x=\"" +
    fmt_fixed(left2, 1) +
    "\" y=\"" +
    fmt_fixed(top, 1) +
    "\" width=\"" +
    fmt_fixed(pw, 1) +
    "\" height=\"" +
    fmt_fixed(ph, 1) +
    "\" fill=\"#f8fafc\" stroke=\"#cbd5e1\"/>\n",
  )
  if polar.viscous {
    for k in 0..<=4 {
      let f = k.to_double() / 4.0
      let cdv = f * cd_max
      let gx = left2 + f * pw
      buf.write_string(
        "  <line x1=\"" +
        fmt_fixed(gx, 1) +
        "\" y1=\"" +
        fmt_fixed(top, 1) +
        "\" x2=\"" +
        fmt_fixed(gx, 1) +
        "\" y2=\"" +
        fmt_fixed(bot, 1) +
        "\" stroke=\"#e2e8f0\"/>\n",
      )
      buf.write_string(
        "  <text x=\"" +
        fmt_fixed(gx, 1) +
        "\" y=\"" +
        fmt_fixed(bot + 16.0, 1) +
        "\" text-anchor=\"middle\" font-size=\"11\" fill=\"#64748b\">" +
        fmt_fixed(cdv, 4) +
        "</text>\n",
      )
      let gy = bot - f * ph
      buf.write_string(
        "  <line x1=\"" +
        fmt_fixed(left2, 1) +
        "\" y1=\"" +
        fmt_fixed(gy, 1) +
        "\" x2=\"" +
        fmt_fixed(left2 + pw, 1) +
        "\" y2=\"" +
        fmt_fixed(gy, 1) +
        "\" stroke=\"#e2e8f0\"/>\n",
      )
    }
    let cd_line = StringBuilder()
    for p in polar.points {
      cd_line.write_string(fmt_fixed(mx2_cd(p.cd), 2))
      cd_line.write_char(',')
      cd_line.write_string(fmt_fixed(my_cl(p.cl), 2))
      cd_line.write_char(' ')
    }
    buf.write_string(
      "  <polyline fill=\"none\" stroke=\"#0f766e\" stroke-width=\"2.2\" points=\"" +
      cd_line.to_string() +
      "\"/>\n",
    )
    for p in polar.points {
      buf.write_string(
        "  <circle cx=\"" +
        fmt_fixed(mx2_cd(p.cd), 2) +
        "\" cy=\"" +
        fmt_fixed(my_cl(p.cl), 2) +
        "\" r=\"3\" fill=\"#0f766e\"/>\n",
      )
    }
    buf.write_string(
      "  <text x=\"" +
      fmt_fixed(left2 + 0.5 * pw, 1) +
      "\" y=\"" +
      fmt_fixed(h - 10.0, 1) +
      "\" text-anchor=\"middle\" font-size=\"12\" fill=\"#334155\">Drag Coefficient CD (Polar CL vs CD)</text>\n",
    )
  } else {
    let mut cm_lo = -0.2
    let mut cm_hi = 0.1
    for p in polar.points {
      if p.cm_quarter_chord < cm_lo {
        cm_lo = p.cm_quarter_chord
      }
      if p.cm_quarter_chord > cm_hi {
        cm_hi = p.cm_quarter_chord
      }
    }
    cm_lo -= 0.05
    cm_hi += 0.05
    let cm_line = StringBuilder()
    for p in polar.points {
      let x = left2 + (p.alpha_deg - a_min) / (a_max - a_min) * pw
      let y = bot - (p.cm_quarter_chord - cm_lo) / (cm_hi - cm_lo) * ph
      cm_line.write_string(fmt_fixed(x, 2))
      cm_line.write_char(',')
      cm_line.write_string(fmt_fixed(y, 2))
      cm_line.write_char(' ')
    }
    buf.write_string(
      "  <polyline fill=\"none\" stroke=\"#7c3aed\" stroke-width=\"2.2\" points=\"" +
      cm_line.to_string() +
      "\"/>\n",
    )
    buf.write_string(
      "  <text x=\"" +
      fmt_fixed(left2 + 0.5 * pw, 1) +
      "\" y=\"" +
      fmt_fixed(h - 10.0, 1) +
      "\" text-anchor=\"middle\" font-size=\"12\" fill=\"#334155\">Pitching Moment CM_c/4 vs alpha (deg)</text>\n",
    )
  }
  buf.write_string("</svg>\n")
  buf.to_string()
}

///|
/// Render a multi-element high-lift system SVG showing global Cp distributions
/// (top panel, inverted y-axis) and true-aspect element geometry (bottom panel).
pub fn render_multi_element_svg(
  result : MultiElementResult,
  width~ : Int32 = 860,
  height~ : Int32 = 540,
) -> String {
  let w = width.to_double()
  let h = height.to_double()
  let pad_l = 68.0
  let pad_r = 28.0
  let pad_t = 44.0
  let pad_b = 34.0
  let plot_w = w - pad_l - pad_r
  let cp_top = pad_t
  let cp_h = (h - pad_t - pad_b) * 0.56
  let geo_top = cp_top + cp_h + 26.0
  let geo_h = h - pad_b - geo_top

  let mut x_min = 1.0e30
  let mut x_max = -1.0e30
  let mut y_min = 1.0e30
  let mut y_max = -1.0e30
  let mut cp_min = -1.0
  let mut cp_max = 1.2
  for e in result.elements {
    for nd in e.nodes {
      if nd.x < x_min {
        x_min = nd.x
      }
      if nd.x > x_max {
        x_max = nd.x
      }
      if nd.y < y_min {
        y_min = nd.y
      }
      if nd.y > y_max {
        y_max = nd.y
      }
      if nd.cp < cp_min {
        cp_min = nd.cp
      }
      if nd.cp > cp_max {
        cp_max = nd.cp
      }
    }
  }
  if x_min >= x_max {
    x_min = 0.0
    x_max = 1.0
  }
  let x_pad = 0.06 * (x_max - x_min)
  let x0 = x_min - x_pad
  let x1 = x_max + x_pad
  cp_min = (cp_min - 0.5).floor()
  cp_max = max_double(1.2, (cp_max + 0.3).ceil())

  fn map_x(xv : Double) -> Double {
    pad_l + (xv - x0) / (x1 - x0) * plot_w
  }
  fn map_cp(cp : Double) -> Double {
    cp_top + (cp - cp_min) / (cp_max - cp_min) * cp_h
  }

  let palette = ["#2563eb", "#059669", "#dc2626", "#7c3aed", "#d97706"]
  let buf = StringBuilder()
  buf.write_string(
    "<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"" +
    width.to_string() +
    "\" height=\"" +
    height.to_string() +
    "\" viewBox=\"0 0 " +
    width.to_string() +
    " " +
    height.to_string() +
    "\" font-family=\"system-ui,-apple-system,sans-serif\">\n",
  )
  buf.write_string(
    "  <rect width=\"100%\" height=\"100%\" fill=\"#ffffff\"/>\n",
  )
  buf.write_string(
    "  <text x=\"" +
    fmt_fixed(pad_l, 1) +
    "\" y=\"26\" font-size=\"15\" font-weight=\"700\" fill=\"#0f172a\">Multi-Element High-Lift (" +
    result.elements.length().to_string() +
    " elements) — alpha=" +
    fmt_fixed(result.conditions.alpha_deg, 2) +
    " deg, CL=" +
    fmt_fixed(result.cl_total, 4) +
    ", CM=" +
    fmt_fixed(result.cm_total, 4) +
    "</text>\n",
  )
  buf.write_string(
    "  <rect x=\"" +
    fmt_fixed(pad_l, 1) +
    "\" y=\"" +
    fmt_fixed(cp_top, 1) +
    "\" width=\"" +
    fmt_fixed(plot_w, 1) +
    "\" height=\"" +
    fmt_fixed(cp_h, 1) +
    "\" fill=\"#f8fafc\" stroke=\"#cbd5e1\" stroke-width=\"1\"/>\n",
  )
  for idx in 0..<result.elements.length() {
    let e = result.elements[idx]
    let col = palette[idx % palette.length()]
    let cp_line = StringBuilder()
    for nd in e.nodes {
      cp_line.write_string(fmt_fixed(map_x(nd.x), 2))
      cp_line.write_char(',')
      cp_line.write_string(fmt_fixed(map_cp(nd.cp), 2))
      cp_line.write_char(' ')
    }
    buf.write_string(
      "  <polyline fill=\"none\" stroke=\"" +
      col +
      "\" stroke-width=\"2.0\" points=\"" +
      cp_line.to_string() +
      "\"/>\n",
    )
    let leg_y = cp_top + 18.0 + idx.to_double() * 16.0
    buf.write_string(
      "  <text x=\"" +
      fmt_fixed(pad_l + plot_w - 210.0, 1) +
      "\" y=\"" +
      fmt_fixed(leg_y, 1) +
      "\" font-size=\"11\" fill=\"" +
      col +
      "\">" +
      xml_escape(e.name) +
      " (CL=" +
      fmt_fixed(e.cl, 3) +
      ")</text>\n",
    )
  }

  let y_span = max_double(y_max - y_min, 0.25)
  let scale_x = plot_w / (x1 - x0)
  let scale_y = geo_h / (y_span * 1.25)
  let scale = min_double(scale_x, scale_y)
  let cx = 0.5 * (x0 + x1)
  let cy = 0.5 * (y_min + y_max)
  let mid_gx = pad_l + 0.5 * plot_w
  let mid_gy = geo_top + 0.5 * geo_h
  buf.write_string(
    "  <rect x=\"" +
    fmt_fixed(pad_l, 1) +
    "\" y=\"" +
    fmt_fixed(geo_top, 1) +
    "\" width=\"" +
    fmt_fixed(plot_w, 1) +
    "\" height=\"" +
    fmt_fixed(geo_h, 1) +
    "\" fill=\"#f8fafc\" stroke=\"#cbd5e1\" stroke-width=\"1\"/>\n",
  )
  for idx in 0..<result.elements.length() {
    let e = result.elements[idx]
    let col = palette[idx % palette.length()]
    let poly = StringBuilder()
    for nd in e.nodes {
      let gx = mid_gx + (nd.x - cx) * scale
      let gy = mid_gy - (nd.y - cy) * scale
      poly.write_string(fmt_fixed(gx, 2))
      poly.write_char(',')
      poly.write_string(fmt_fixed(gy, 2))
      poly.write_char(' ')
    }
    buf.write_string(
      "  <polygon fill=\"" +
      col +
      "\" fill-opacity=\"0.22\" stroke=\"" +
      col +
      "\" stroke-width=\"1.8\" points=\"" +
      poly.to_string() +
      "\"/>\n",
    )
  }
  buf.write_string("</svg>\n")
  buf.to_string()
}

///|
/// Render a 3D finite-wing spanwise loading SVG plotting normalized circulation
/// `Gamma(eta)/Gamma_0`, ideal elliptic reference `sqrt(1 - eta^2)`, and local `cl(eta)`.
pub fn render_wing_loading_svg(
  result : Wing3DResult,
  width~ : Int32 = 820,
  height~ : Int32 = 420,
) -> String {
  let w = width.to_double()
  let h = height.to_double()
  let pad_l = 64.0
  let pad_r = 28.0
  let pad_t = 48.0
  let pad_b = 44.0
  let pw = w - pad_l - pad_r
  let ph = h - pad_t - pad_b

  let gamma0 = if result.stations.is_empty() {
    1.0
  } else {
    max_double(result.stations[0].gamma.abs(), 1.0e-9)
  }
  let mut max_cl = 1.0
  for st in result.stations {
    if st.cl_local.abs() > max_cl {
      max_cl = st.cl_local.abs()
    }
  }
  let y_max = max_double(1.15, (max_cl * 1.15 * 10.0).ceil() / 10.0)
  fn map_x(eta : Double) -> Double {
    pad_l + eta * pw
  }
  fn map_y(v : Double) -> Double {
    pad_t + ph - v / y_max * ph
  }

  let buf = StringBuilder()
  buf.write_string(
    "<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"" +
    width.to_string() +
    "\" height=\"" +
    height.to_string() +
    "\" viewBox=\"0 0 " +
    width.to_string() +
    " " +
    height.to_string() +
    "\" font-family=\"system-ui,-apple-system,sans-serif\">\n",
  )
  buf.write_string(
    "  <rect width=\"100%\" height=\"100%\" fill=\"#ffffff\"/>\n",
  )
  buf.write_string(
    "  <text x=\"" +
    fmt_fixed(pad_l, 1) +
    "\" y=\"28\" font-size=\"15\" font-weight=\"700\" fill=\"#0f172a\">3D Wing Lifting-Line: " +
    xml_escape(result.wing.name) +
    " (AR=" +
    fmt_fixed(result.aspect_ratio, 2) +
    ", CL=" +
    fmt_fixed(result.cl_3d, 4) +
    ", CDi=" +
    fmt_fixed(result.cd_induced, 5) +
    ", e=" +
    fmt_fixed(result.oswald_efficiency, 4) +
    ")</text>\n",
  )
  buf.write_string(
    "  <rect x=\"" +
    fmt_fixed(pad_l, 1) +
    "\" y=\"" +
    fmt_fixed(pad_t, 1) +
    "\" width=\"" +
    fmt_fixed(pw, 1) +
    "\" height=\"" +
    fmt_fixed(ph, 1) +
    "\" fill=\"#f8fafc\" stroke=\"#cbd5e1\" stroke-width=\"1\"/>\n",
  )
  let ell_pts = StringBuilder()
  for k in 0..<=40 {
    let eta = k.to_double() / 40.0
    let val = max_double(1.0 - eta * eta, 0.0).sqrt()
    ell_pts.write_string(fmt_fixed(map_x(eta), 2))
    ell_pts.write_char(',')
    ell_pts.write_string(fmt_fixed(map_y(val), 2))
    ell_pts.write_char(' ')
  }
  buf.write_string(
    "  <polyline fill=\"none\" stroke=\"#94a3b8\" stroke-dasharray=\"5,4\" stroke-width=\"1.8\" points=\"" +
    ell_pts.to_string() +
    "\"/>\n",
  )
  let gam_pts = StringBuilder()
  let cl_pts = StringBuilder()
  for st in result.stations {
    let gx = map_x(st.eta)
    gam_pts.write_string(fmt_fixed(gx, 2))
    gam_pts.write_char(',')
    gam_pts.write_string(fmt_fixed(map_y(st.gamma / gamma0), 2))
    gam_pts.write_char(' ')
    cl_pts.write_string(fmt_fixed(gx, 2))
    cl_pts.write_char(',')
    cl_pts.write_string(fmt_fixed(map_y(st.cl_local), 2))
    cl_pts.write_char(' ')
  }
  buf.write_string(
    "  <polyline fill=\"none\" stroke=\"#2563eb\" stroke-width=\"2.4\" points=\"" +
    gam_pts.to_string() +
    "\"/>\n",
  )
  buf.write_string(
    "  <polyline fill=\"none\" stroke=\"#dc2626\" stroke-width=\"2.0\" points=\"" +
    cl_pts.to_string() +
    "\"/>\n",
  )
  buf.write_string(
    "  <text x=\"" +
    fmt_fixed(pad_l + pw - 210.0, 1) +
    "\" y=\"" +
    fmt_fixed(pad_t + 22.0, 1) +
    "\" font-size=\"11\" fill=\"#2563eb\">Blue: Gamma(eta) / Gamma(0)</text>\n",
  )
  buf.write_string(
    "  <text x=\"" +
    fmt_fixed(pad_l + pw - 210.0, 1) +
    "\" y=\"" +
    fmt_fixed(pad_t + 38.0, 1) +
    "\" font-size=\"11\" fill=\"#dc2626\">Red: Local section cl(eta)</text>\n",
  )
  buf.write_string(
    "  <text x=\"" +
    fmt_fixed(pad_l + pw - 210.0, 1) +
    "\" y=\"" +
    fmt_fixed(pad_t + 54.0, 1) +
    "\" font-size=\"11\" fill=\"#64748b\">Dashed: Ideal elliptic loading</text>\n",
  )
  buf.write_string(
    "  <text x=\"" +
    fmt_fixed(pad_l + 0.5 * pw, 1) +
    "\" y=\"" +
    fmt_fixed(h - 12.0, 1) +
    "\" text-anchor=\"middle\" font-size=\"12\" fill=\"#334155\">Normalized semi-span eta = 2y / b (0 = root, 1 = tip)</text>\n",
  )
  buf.write_string("</svg>\n")
  buf.to_string()
}

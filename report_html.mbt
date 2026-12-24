///|
/// Render a self-contained offline HTML5 aerodynamic engineering dashboard embedding
/// the Cp/geometry SVG, polar SVG, 6-check physics audit certificate, and full polar table.
pub fn render_html_report(
  airfoil : Airfoil,
  result : AeroResult,
  polar : PolarTable,
  audit : AeroAuditCertificate,
) -> String {
  let cp_svg = render_airfoil_cp_svg(airfoil, result)
  let polar_svg = render_polar_svg(polar)
  let badge_bg = if audit.all_passed { "#dcfce7" } else { "#fee2e2" }
  let badge_fg = if audit.all_passed { "#166534" } else { "#991b1b" }
  let badge_text = if audit.all_passed {
    "AUDIT PASSED (6/6)"
  } else {
    "AUDIT FAILED"
  }
  let ld_str = match result.lift_to_drag {
    Some(v) => fmt_fixed(v, 2)
    None => "N/A"
  }
  let mcr_str = match result.critical_mach {
    Some(v) => fmt_fixed(v, 3)
    None => "N/A"
  }
  let xac_str = match polar.aerodynamic_center_x {
    Some(v) => fmt_fixed(v, 4) + " c"
    None => "N/A"
  }
  let ldmax_str = match polar.ld_max {
    Some(v) => fmt_fixed(v, 1)
    None => "N/A"
  }
  let buf = StringBuilder()
  buf.write_string("<!DOCTYPE html>\n<html lang=\"en\">\n<head>\n")
  buf.write_string("<meta charset=\"utf-8\">\n<title>")
  buf.write_string(xml_escape(result.airfoil_name))
  buf.write_string(" — MoonBit Airfoil Report</title>\n")
  buf.write_string(
    "<style>body{font-family:system-ui,-apple-system,sans-serif;max-width:1020px;margin:24px auto;padding:0 16px;color:#0f172a;background:#f8fafc}header{display:flex;justify-content:space-between;align-items:center;border-bottom:2px solid #e2e8f0;padding-bottom:12px;margin-bottom:20px}.badge{padding:6px 12px;border-radius:999px;font-weight:700;font-size:13px;background:" +
    badge_bg +
    ";color:" +
    badge_fg +
    "}.cards{display:grid;grid-template-columns:repeat(4,1fr);gap:12px;margin-bottom:20px}.card{background:#fff;border:1px solid #e2e8f0;border-radius:8px;padding:12px}.card label{font-size:11px;color:#64748b;display:block;text-transform:uppercase}.card strong{font-size:20px}.panel{background:#fff;border:1px solid #e2e8f0;border-radius:8px;padding:16px;margin-bottom:20px;overflow-x:auto}table{width:100%;border-collapse:collapse;font-size:13px}th,td{padding:6px 10px;border-bottom:1px solid #e2e8f0;text-align:right}th:first-child,td:first-child{text-align:left}th{background:#f1f5f9}</style>\n",
  )
  buf.write_string(
    "</head>\n<body>\n<header>\n<div><h1 style=\"margin:0;font-size:22px\">",
  )
  buf.write_string(xml_escape(result.airfoil_name))
  buf.write_string(
    "</h1><div style=\"color:#475569;font-size:13px\">MoonBit Airfoil v0.1.1 | alpha=",
  )
  buf.write_string(fmt_fixed(result.conditions.alpha_deg, 2))
  buf.write_string(" deg | Re=")
  buf.write_string(fmt_fixed(result.conditions.reynolds / 1.0e6, 2))
  buf.write_string("e6 | Mach=")
  buf.write_string(fmt_fixed(result.conditions.mach, 2))
  if result.conditions.viscous {
    let tr_name = match result.conditions.transition_model {
      EnEnvelope =>
        "Drela e^N (Ncrit=" + fmt_fixed(result.conditions.ncrit, 1) + ")"
      Michel => "Michel"
    }
    buf.write_string(" | Transition=" + tr_name)
  }
  buf.write_string("</div></div>\n<span class=\"badge\">")
  buf.write_string(badge_text)
  buf.write_string("</span>\n</header>\n")

  // KPI cards
  let wake_str = match (result.upper_bl, result.lower_bl) {
    (Some(u), Some(l)) => fmt_fixed(integrate_wake_drag(u, l), 5)
    _ => "N/A"
  }
  let nmax_str = match (result.upper_bl, result.lower_bl) {
    (Some(u), Some(l)) =>
      fmt_fixed(max_double(u.max_n_factor, l.max_n_factor), 2)
    _ => "N/A"
  }
  buf.write_string("<section class=\"cards\">\n")
  let cards = [
    ("Lift Coefficient CL", fmt_fixed(result.cl, 4)),
    ("Drag CD (Squire-Young)", fmt_fixed(result.cd, 5)),
    ("Wake Drag CD (Integral)", wake_str),
    ("Lift-to-Drag L/D", ld_str),
    ("Moment CM (c/4)", fmt_fixed(result.cm_quarter_chord, 4)),
    ("Critical Mach Mcr", mcr_str),
    ("Aerodynamic Center", xac_str),
    ("Peak Polar (L/D)max", ldmax_str),
    (
      "Drag CDf / CDp",
      fmt_fixed(result.cd_friction, 5) +
      " / " +
      fmt_fixed(result.cd_pressure, 5),
    ),
    ("Max e^N Factor", nmax_str),
    ("Min Cp", fmt_fixed(result.cp_min, 3)),
    ("Streamfn Residual", fmt_fixed(result.streamfunction_residual, 6)),
  ]
  for pair in cards {
    buf.write_string("<div class=\"card\"><label>")
    buf.write_string(pair.0)
    buf.write_string("</label><strong>")
    buf.write_string(pair.1)
    buf.write_string("</strong></div>\n")
  }
  buf.write_string("</section>\n")

  // Embedded SVGs
  buf.write_string("<section class=\"panel\">")
  buf.write_string(cp_svg)
  buf.write_string("</section>\n<section class=\"panel\">")
  buf.write_string(polar_svg)
  buf.write_string("</section>\n")

  // Audit table
  buf.write_string(
    "<section class=\"panel\"><h2 style=\"margin-top:0;font-size:16px\">Physics Conservation Audit Certificate</h2><table><thead><tr><th>Check</th><th>Status</th><th>Actual</th><th>Tolerance</th><th>Description</th></tr></thead><tbody>\n",
  )
  for c in audit.checks {
    buf.write_string("<tr><td>")
    buf.write_string(xml_escape(c.name))
    buf.write_string("</td><td>")
    buf.write_string(if c.passed { "PASS" } else { "FAIL" })
    buf.write_string("</td><td>")
    buf.write_string(fmt_fixed(c.actual, 6))
    buf.write_string("</td><td>")
    buf.write_string(fmt_fixed(c.tolerance, 6))
    buf.write_string("</td><td style=\"text-align:left\">")
    buf.write_string(xml_escape(c.detail))
    buf.write_string("</td></tr>\n")
  }
  buf.write_string("</tbody></table></section>\n")

  // Polar table
  buf.write_string(
    "<section class=\"panel\"><h2 style=\"margin-top:0;font-size:16px\">Aerodynamic Polar Table</h2><table><thead><tr><th>alpha (deg)</th><th>CL</th><th>CD</th><th>CDf</th><th>CDp</th><th>CM (c/4)</th><th>L/D</th><th>Top Xtr</th><th>Bot Xtr</th></tr></thead><tbody>\n",
  )
  for p in polar.points {
    let pld = match p.lift_to_drag {
      Some(v) => fmt_fixed(v, 1)
      None => "-"
    }
    let xu = match p.xtr_upper {
      Some(v) => fmt_fixed(v, 3)
      None => "1.000"
    }
    let xl = match p.xtr_lower {
      Some(v) => fmt_fixed(v, 3)
      None => "1.000"
    }
    buf.write_string("<tr><td>")
    buf.write_string(fmt_fixed(p.alpha_deg, 2))
    buf.write_string("</td><td>")
    buf.write_string(fmt_fixed(p.cl, 4))
    buf.write_string("</td><td>")
    buf.write_string(fmt_fixed(p.cd, 5))
    buf.write_string("</td><td>")
    buf.write_string(fmt_fixed(p.cd_friction, 5))
    buf.write_string("</td><td>")
    buf.write_string(fmt_fixed(p.cd_pressure, 5))
    buf.write_string("</td><td>")
    buf.write_string(fmt_fixed(p.cm_quarter_chord, 4))
    buf.write_string("</td><td>")
    buf.write_string(pld)
    buf.write_string("</td><td>")
    buf.write_string(xu)
    buf.write_string("</td><td>")
    buf.write_string(xl)
    buf.write_string("</td></tr>\n")
  }
  buf.write_string("</tbody></table></section>\n</body>\n</html>\n")
  buf.to_string()
}

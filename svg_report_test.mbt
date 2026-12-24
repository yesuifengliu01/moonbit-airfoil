///|
test "SVG Cp/polar renderers and HTML report produce escaped standalone outputs" {
  let base = @airfoil.Airfoil::naca4("2412", n_panels=80)
  let foil : @airfoil.Airfoil = {
    name: "NACA <2412> & \"Demo\"",
    points: base.points,
  }
  let res = @airfoil.analyze(foil, @airfoil.FlowConditions::viscous(4.0, 1.0e6))
  let polar = @airfoil.run_polar_sweep(
    foil,
    @airfoil.FlowConditions::viscous(0.0, 1.0e6),
    -2.0,
    6.0,
    2.0,
  )
  let cert = @airfoil.audit_aero_result(foil, res)

  let cp_svg = @airfoil.render_airfoil_cp_svg(foil, res)
  assert_true(cp_svg.has_prefix("<svg "))
  assert_true(cp_svg.contains("</svg>"))
  assert_true(cp_svg.contains("&lt;2412&gt; &amp; &quot;Demo&quot;"))
  assert_true(cp_svg.contains("<polyline"))
  assert_true(cp_svg.contains("<polygon"))

  let pol_svg = @airfoil.render_polar_svg(polar)
  assert_true(pol_svg.has_prefix("<svg "))
  assert_true(pol_svg.contains("</svg>"))
  assert_true(pol_svg.contains("Drag Coefficient CD"))

  let html = @airfoil.render_html_report(foil, res, polar, cert)
  assert_true(html.has_prefix("<!DOCTYPE html>"))
  assert_true(html.contains("AUDIT PASSED (6/6)"))
  assert_true(html.contains("Aerodynamic Polar Table"))
}

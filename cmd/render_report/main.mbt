///|
fn main raise {
  let foil = @airfoil.Airfoil::naca4("2412", n_panels=140)
  let res = @airfoil.analyze(foil, @airfoil.FlowConditions::viscous(4.0, 1.0e6))
  let cert = @airfoil.audit_aero_result(foil, res)
  let polar = @airfoil.run_polar_sweep(
    foil,
    @airfoil.FlowConditions::viscous(0.0, 1.0e6),
    -4.0,
    12.0,
    2.0,
  )
  println(@airfoil.render_html_report(foil, res, polar, cert))
}

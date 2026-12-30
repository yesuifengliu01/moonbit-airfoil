///|
fn main raise {
  let n2412 = @airfoil.Airfoil::naca4("2412", n_panels=140)
  let metrics = n2412.metrics()
  let cond = @airfoil.FlowConditions::viscous(4.0, 1.0e6, mach=0.2, ncrit=9.0)
  let res = @airfoil.analyze(n2412, cond)
  let cert = @airfoil.audit_aero_result(n2412, res)
  let polar = @airfoil.run_polar_sweep(
    n2412,
    @airfoil.FlowConditions::viscous(0.0, 1.0e6),
    -4.0,
    10.0,
    2.0,
  )
  println("=== MoonBit Airfoil v0.1.3 ===")
  println(
    "Airfoil: " +
    metrics.name +
    " | panels=" +
    metrics.panel_count.to_string() +
    " | t/c=" +
    metrics.max_thickness.to_string() +
    " | camber=" +
    metrics.max_camber.to_string(),
  )
  println(
    "Alpha=4.0 deg, Re=1e6, M=0.20, Ncrit=9: CL=" +
    res.cl.to_string() +
    " CD=" +
    res.cd.to_string() +
    " CM=" +
    res.cm_quarter_chord.to_string() +
    " audit_passed=" +
    cert.all_passed.to_string(),
  )
  match (res.upper_bl, res.lower_bl) {
    (Some(u), Some(l)) =>
      println(
        "Wake momentum cross-check: CD_SY=" +
        res.cd.to_string() +
        " CD_wake=" +
        @airfoil.integrate_wake_drag(u, l).to_string(),
      )
    (None, _) | (_, None) =>
      println("Wake momentum cross-check: inviscid mode (N/A)")
  }
  match (polar.alpha_zero_lift_deg, polar.ld_max, polar.aerodynamic_center_x) {
    (Some(azl), Some(ld), Some(xac)) =>
      println(
        "Polar summary: alpha_L0=" +
        azl.to_string() +
        " deg | (L/D)max=" +
        ld.to_string() +
        " | x_ac=" +
        xac.to_string(),
      )
    (None, _, _) | (_, None, _) | (_, _, None) =>
      println("Polar summary: insufficient converged points")
  }
  // Exact Joukowsky conformal cross-check
  let jouk = @airfoil.Airfoil::joukowsky(-0.08, 0.06, n_panels=140)
  let j_num = @airfoil.analyze_inviscid(jouk, 4.0)
  let j_exact = @airfoil.joukowsky_exact(-0.08, 0.06, 4.0, n_panels=140)
  let rel_err = (j_num.cl - j_exact.cl).abs() / j_exact.cl
  println(
    "Joukowsky conformal check (alpha=4 deg): Cl_panel=" +
    j_num.cl.to_string() +
    " Cl_exact=" +
    j_exact.cl.to_string() +
    " rel_err=" +
    rel_err.to_string(),
  )
  // Multi-element high-lift slotted flap
  let elems = @airfoil.multi_element_slotted_flap(flap_deflection_deg=22.0)
  let multi = @airfoil.analyze_multi_element(
    elems,
    @airfoil.FlowConditions::inviscid(4.0),
  )
  println(
    "Multi-element 2-body slotted flap (22 deg): CL_total=" +
    multi.cl_total.to_string() +
    " psi_res=" +
    multi.streamfunction_residual.to_string(),
  )
  // Exact method-of-images ground effect
  let ge = @airfoil.analyze_ground_effect(
    n2412,
    0.25,
    @airfoil.FlowConditions::inviscid(6.0),
  )
  println(
    "Ground effect (h/c=0.25, alpha=6 deg): CL=" +
    ge.cl.to_string() +
    " CL/CL_inf=" +
    ge.cl_ratio.to_string() +
    " ground_psi_res=" +
    ge.ground_streamfunction_residual.to_string(),
  )
  // Kulfan CST fit + Prandtl 3D finite wing
  let fit = @airfoil.fit_cst(n2412, order=6)
  println("Kulfan CST order-6 fit RMS=" + fit.rms_error.to_string())
  let wing = @airfoil.Wing3D::tapered(
    "Tapered-AR8",
    8.0,
    1.4,
    0.6,
    twist_deg=-2.0,
  )
  let w3d = @airfoil.solve_lifting_line(
    wing,
    n2412,
    @airfoil.FlowConditions::viscous(5.0, 2.5e6),
  )
  println(
    "3D Wing Lifting-Line (AR=" +
    w3d.aspect_ratio.to_string() +
    "): CL_3D=" +
    w3d.cl_3d.to_string() +
    " CDi=" +
    w3d.cd_induced.to_string() +
    " CD0=" +
    w3d.cd_profile.to_string() +
    " Oswald_e=" +
    w3d.oswald_efficiency.to_string(),
  )
}

///|
/// Standalone public-API consumer verifying cross-backend determinism (JS / Wasm-GC / Native)
/// across all aerodynamic solvers: panel, Drela e^N BL + wake integration, multi-element,
/// method-of-images ground effect, Kulfan CST, Glauert thin-airfoil, Prandtl 3D lifting-line,
/// and SplitMix64 Monte Carlo manufacturing tolerance.
fn main raise {
  let n0012 = @airfoil.Airfoil::naca4("0012", n_panels=140)
  let n2412 = @airfoil.Airfoil::naca4("2412", n_panels=140)
  let n23012 = @airfoil.Airfoil::naca5("23012", n_panels=140)
  let jsym = @airfoil.Airfoil::joukowsky(-0.08, 0.0, n_panels=140)
  let jcam = @airfoil.Airfoil::joukowsky(-0.08, 0.06, n_panels=140)

  // Round-trip Selig & Lednicer serialization
  let (rt_selig, fmt_s) = @airfoil.Airfoil::from_dat(n2412.to_selig_dat())
  let (rt_led, fmt_l) = @airfoil.Airfoil::from_dat(n0012.to_lednicer_dat())

  let r_n0012 = @airfoil.analyze(
    rt_led,
    @airfoil.FlowConditions::viscous(0.0, 3.0e6),
  )
  let r_n2412 = @airfoil.analyze(
    rt_selig,
    @airfoil.FlowConditions::viscous(4.0, 1.0e6, mach=0.3),
  )
  let r_n23012 = @airfoil.analyze(
    n23012,
    @airfoil.FlowConditions::viscous(2.0, 2.0e6),
  )
  let r_jsym = @airfoil.analyze_inviscid(jsym, 5.0)
  let r_jcam = @airfoil.analyze_inviscid(jcam, 4.0)
  let e_jsym = @airfoil.joukowsky_exact(-0.08, 0.0, 5.0, n_panels=140)
  let e_jcam = @airfoil.joukowsky_exact(-0.08, 0.06, 4.0, n_panels=140)

  let wake_cd_0012 = match (r_n0012.upper_bl, r_n0012.lower_bl) {
    (Some(u), Some(l)) => @airfoil.integrate_wake_drag(u, l)
    _ => 0.0
  }

  let cl_target = @airfoil.solve_for_cl(
    n2412,
    @airfoil.FlowConditions::viscous(0.0, 1.0e6),
    0.50,
  )
  let flapped = n2412.deflect_flap(0.75, 10.0)
  let r_flap = @airfoil.analyze_inviscid(flapped, 0.0)

  // Multi-element 2-body slotted flap
  let elems2 = @airfoil.multi_element_slotted_flap(flap_deflection_deg=20.0)
  let r_multi = @airfoil.analyze_multi_element(
    elems2,
    @airfoil.FlowConditions::inviscid(4.0),
  )

  // Exact method-of-images ground effect
  let r_ge = @airfoil.analyze_ground_effect(
    n2412,
    0.25,
    @airfoil.FlowConditions::inviscid(6.0),
  )

  // Kulfan CST fit + supercritical preset + DLS inverse-Cp
  let cst_fit = @airfoil.fit_cst(n2412, order=6)
  let sc_foil = @airfoil.CstAirfoil::supercritical_preset().to_airfoil(
    n_panels=100,
  )
  let r_sc = @airfoil.analyze(
    sc_foil,
    @airfoil.FlowConditions::viscous(2.0, 2.0e6),
  )
  let inv_cp = @airfoil.optimize_inverse_cp(
    @airfoil.fit_cst(@airfoil.Airfoil::naca4("0012", n_panels=64), order=4).cst,
    @airfoil.Airfoil::naca4("2412", n_panels=64),
    @airfoil.FlowConditions::inviscid(3.0),
    max_iter=6,
    n_panels=64,
  )

  // Glauert thin-airfoil theory
  let r_thin = @airfoil.analyze_thin_airfoil(n2412, 4.0)

  // Prandtl 3D finite-wing lifting-line (elliptic + tapered viscous)
  let ell_wing = @airfoil.Wing3D::elliptic("Elliptic-AR8", 10.0, 1.5)
  let r_ell = @airfoil.solve_lifting_line_section(
    ell_wing,
    "Ideal",
    6.283185307179586,
    -2.0,
    6.0,
    n_terms=25,
  )
  let tap_wing = @airfoil.Wing3D::tapered(
    "Tapered-0.4-AR8",
    8.0,
    1.0 / 0.7,
    0.4 / 0.7,
  )
  let r_tap = @airfoil.solve_lifting_line(
    tap_wing,
    n2412,
    @airfoil.FlowConditions::viscous(5.0, 2.5e6),
    n_terms=25,
  )

  // SplitMix64 deterministic Monte Carlo manufacturing tolerance
  let mc = @airfoil.run_monte_carlo_tolerance(
    @airfoil.Airfoil::naca4("2412", n_panels=64),
    @airfoil.FlowConditions::viscous(4.0, 2.0e6),
    n_trials=12,
    seed=0x517CC1B727220A95UL,
    min_ld_spec=Some(60.0),
  )

  let audit_ok = @airfoil.audit_aero_result(rt_led, r_n0012).all_passed &&
    @airfoil.audit_aero_result(rt_selig, r_n2412).all_passed &&
    @airfoil.audit_aero_result(n23012, r_n23012).all_passed &&
    @airfoil.audit_aero_result(jsym, r_jsym).all_passed &&
    @airfoil.audit_aero_result(jcam, r_jcam).all_passed &&
    @airfoil.audit_aero_result(sc_foil, r_sc).all_passed

  let out : Json = {
    "selig_roundtrip": ToJson::to_json(fmt_s == @airfoil.Selig),
    "lednicer_roundtrip": ToJson::to_json(fmt_l == @airfoil.Lednicer),
    "all_audits_passed": ToJson::to_json(audit_ok),
    "naca0012_cl": ToJson::to_json(r_n0012.cl),
    "naca0012_cd": ToJson::to_json(r_n0012.cd),
    "naca0012_wake_cd": ToJson::to_json(wake_cd_0012),
    "naca2412_cl": ToJson::to_json(r_n2412.cl),
    "naca2412_cd": ToJson::to_json(r_n2412.cd),
    "naca2412_cm": ToJson::to_json(r_n2412.cm_quarter_chord),
    "naca23012_cl": ToJson::to_json(r_n23012.cl),
    "naca23012_cd": ToJson::to_json(r_n23012.cd),
    "joukowsky_sym_cl": ToJson::to_json(r_jsym.cl),
    "joukowsky_sym_exact_cl": ToJson::to_json(e_jsym.cl),
    "joukowsky_cam_cl": ToJson::to_json(r_jcam.cl),
    "joukowsky_cam_exact_cl": ToJson::to_json(e_jcam.cl),
    "inverse_cl_alpha_deg": ToJson::to_json(cl_target.conditions.alpha_deg),
    "inverse_cl_achieved": ToJson::to_json(cl_target.cl),
    "flap10_cl": ToJson::to_json(r_flap.cl),
    "multi_slotted_cl": ToJson::to_json(r_multi.cl_total),
    "multi_slotted_cm": ToJson::to_json(r_multi.cm_total),
    "ground_effect_cl": ToJson::to_json(r_ge.cl),
    "ground_effect_ratio": ToJson::to_json(r_ge.cl_ratio),
    "cst_fit_rms": ToJson::to_json(cst_fit.rms_error),
    "cst_supercritical_cl": ToJson::to_json(r_sc.cl),
    "cst_supercritical_cd": ToJson::to_json(r_sc.cd),
    "inverse_cp_final_rms": ToJson::to_json(inv_cp.final_rms_cp),
    "inverse_cp_reduction": ToJson::to_json(inv_cp.reduction_ratio),
    "thin_airfoil_alpha_l0": ToJson::to_json(r_thin.alpha_zero_lift_deg),
    "thin_airfoil_cm": ToJson::to_json(r_thin.cm_quarter_chord),
    "wing3d_elliptic_cl": ToJson::to_json(r_ell.cl_3d),
    "wing3d_elliptic_oswald": ToJson::to_json(r_ell.oswald_efficiency),
    "wing3d_tapered_cl": ToJson::to_json(r_tap.cl_3d),
    "wing3d_tapered_cd_total": ToJson::to_json(r_tap.cd_total),
    "wing3d_tapered_oswald": ToJson::to_json(r_tap.oswald_efficiency),
    "mc_cl_mean": ToJson::to_json(mc.cl_dist.mean),
    "mc_cd_p90": ToJson::to_json(mc.cd_dist.p90),
    "mc_yield_rate": ToJson::to_json(mc.yield_pass_rate),
  }
  println(out.stringify())
}

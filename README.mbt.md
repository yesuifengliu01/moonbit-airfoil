# MoonBit Airfoil Executable Documentation

These runnable MoonBit examples are executed automatically by `moon test` across JS, Wasm-GC, and Native backends.

## 1. Parametric NACA 2412 Viscous Analysis (Drela $e^N$), Wake Drag & 6-Check Physics Audit

```mbt check
///|
test {
  let foil = @airfoil.Airfoil::naca4("2412", n_panels=120)
  let cond = @airfoil.FlowConditions::viscous(4.0, 1.0e6, mach=0.2, ncrit=9.0)
  let res = @airfoil.analyze(foil, cond)
  let cert = @airfoil.audit_aero_result(foil, res)
  assert_true(cert.all_passed)
  assert_true(res.cl > 0.60 && res.cl < 0.80)
  assert_true(res.cd > 0.005 && res.cd < 0.012)
  match (res.upper_bl, res.lower_bl) {
    (Some(u), Some(l)) => {
      let wake_cd = @airfoil.integrate_wake_drag(u, l)
      assert_true((wake_cd - res.cd).abs() / res.cd < 0.08)
    }
    _ => fail("expected viscous boundary layers")
  }
}
```

## 2. Exact Joukowsky Conformal Oracle Verification

```mbt check
///|
test {
  let foil = @airfoil.Airfoil::joukowsky(-0.08, 0.0, n_panels=140)
  let num = @airfoil.analyze_inviscid(foil, 5.0)
  let exact = @airfoil.joukowsky_exact(-0.08, 0.0, 5.0, n_panels=140)
  let rel_err = (num.cl - exact.cl).abs() / exact.cl
  assert_true(rel_err < 0.005)
}
```

## 3. Polar Sweep, Inverse Fixed-CL Solve & Flap Deflection

```mbt check
///|
test {
  let foil = @airfoil.Airfoil::naca4("2412", n_panels=100)
  let base = @airfoil.FlowConditions::viscous(0.0, 1.0e6)
  let polar = @airfoil.run_polar_sweep(foil, base, -2.0, 6.0, 2.0)
  assert_eq(polar.points.length(), 5)
  let target = @airfoil.solve_for_cl(foil, base, 0.50)
  assert_true((target.cl - 0.50).abs() < 1.0e-3)
  let flapped = foil.deflect_flap(0.75, 10.0)
  let r_clean = @airfoil.analyze_inviscid(foil, 0.0)
  let r_flap = @airfoil.analyze_inviscid(flapped, 0.0)
  assert_true(r_flap.cl > r_clean.cl + 0.4)
}
```

## 4. Multi-Element Slotted Flap & Exact Method-of-Images Ground Effect

```mbt check
///|
test {
  let elems = @airfoil.multi_element_slotted_flap(flap_deflection_deg=22.0)
  let multi = @airfoil.analyze_multi_element(
    elems,
    @airfoil.FlowConditions::inviscid(4.0),
  )
  assert_true(multi.cl_total > 2.0)
  assert_true(multi.streamfunction_residual < 1.0e-11)
  assert_true(multi.kutta_max_residual < 1.0e-11)

  let n2412 = @airfoil.Airfoil::naca4("2412", n_panels=80)
  let ge = @airfoil.analyze_ground_effect(
    n2412,
    0.25,
    @airfoil.FlowConditions::inviscid(6.0),
  )
  assert_true(ge.ground_streamfunction_residual < 1.0e-12)
  assert_true(ge.cl_ratio > 1.08)
}
```

## 5. Kulfan CST Parameterization, Supercritical Preset & DLS Inverse-Cp Design

```mbt check
///|
test {
  let foil = @airfoil.Airfoil::naca4("2412", n_panels=120)
  let fit = @airfoil.fit_cst(foil, order=6)
  assert_true(fit.rms_error < 4.0e-4)
  let sc = @airfoil.CstAirfoil::supercritical_preset().to_airfoil(n_panels=100)
  let res = @airfoil.analyze(sc, @airfoil.FlowConditions::viscous(2.0, 2.0e6))
  assert_true(@airfoil.audit_aero_result(sc, res).all_passed)

  let start_cst = @airfoil.fit_cst(
      @airfoil.Airfoil::naca4("0012", n_panels=80),
      order=4,
    ).cst
  let inv = @airfoil.optimize_inverse_cp(
    start_cst,
    @airfoil.Airfoil::naca4("2412", n_panels=80),
    @airfoil.FlowConditions::inviscid(3.0),
    max_iter=6,
    n_panels=64,
  )
  assert_true(inv.reduction_ratio > 20.0)
}
```

## 6. Glauert Thin-Airfoil Theory & Prandtl 3D Finite-Wing Lifting-Line

```mbt check
///|
test {
  let foil = @airfoil.Airfoil::naca4("2412", n_panels=90)
  let tat = @airfoil.analyze_thin_airfoil(foil, 4.0)
  assert_true(tat.alpha_zero_lift_deg < -1.9 && tat.alpha_zero_lift_deg > -2.3)

  let ell = @airfoil.Wing3D::elliptic("Elliptic", 10.0, 1.5)
  let r_ell = @airfoil.solve_lifting_line(
    ell,
    foil,
    @airfoil.FlowConditions::inviscid(5.0),
  )
  assert_true((r_ell.oswald_efficiency - 1.0).abs() < 1.0e-11)

  let tap = @airfoil.Wing3D::tapered("Tapered", 8.0, 1.4, 0.6, twist_deg=-2.0)
  let r_tap = @airfoil.solve_lifting_line(
    tap,
    foil,
    @airfoil.FlowConditions::viscous(5.0, 2.5e6),
  )
  assert_true(
    r_tap.oswald_efficiency > 0.96 && r_tap.cd_total > r_tap.cd_induced,
  )
}
```

## 7. SplitMix64 Manufacturing Tolerance & Leading-Edge Roughness Qualification

```mbt check
///|
test {
  let foil = @airfoil.Airfoil::naca4("2412", n_panels=64)
  let cond = @airfoil.FlowConditions::viscous(4.0, 2.0e6)
  let sens = @airfoil.run_tolerance_sensitivity(foil, cond)
  assert_true(sens.roughness_cd_penalty_pct > 15.0)
  let mc = @airfoil.run_monte_carlo_tolerance(
    foil,
    cond,
    n_trials=10,
    seed=0x517CC1B727220A95UL,
    min_ld_spec=Some(60.0),
  )
  assert_eq(mc.trials_converged, 10)
  assert_true(
    mc.cl_dist.p10 <= mc.cl_dist.p50 && mc.cl_dist.p50 <= mc.cl_dist.p90,
  )
}
```

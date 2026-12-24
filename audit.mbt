///|
/// Run an independent six-check physics & mathematical conservation audit on an
/// aerodynamic solution (`AeroResult`) for `airfoil`.
pub fn audit_aero_result(
  airfoil : Airfoil,
  result : AeroResult,
) -> AeroAuditCertificate {
  let checks : Array[AuditCheck] = []

  // 1. Geometry integrity
  let val = airfoil.validate()
  let err_count = val.issues.iter().filter(it => it.severity == "error").count()
  checks.push({
    name: "geometry_integrity",
    passed: val.valid,
    actual: err_count.to_double(),
    tolerance: 0.0,
    detail: if val.valid {
      "non-self-intersecting CCW contour with positive enclosed area"
    } else {
      "geometry validation errors detected"
    },
  })

  // 2. Streamfunction Dirichlet residual
  let psi_tol = 1.0e-10
  let psi_ok = is_finite(result.streamfunction_residual) &&
    result.streamfunction_residual <= psi_tol
  checks.push({
    name: "streamfunction_boundary_residual",
    passed: psi_ok,
    actual: result.streamfunction_residual,
    tolerance: psi_tol,
    detail: "max_i |psi(x_i, y_i) - psi_0| across all boundary nodes",
  })

  // 3. Trailing-edge Kutta condition
  let kutta_tol = 1.0e-10
  let kutta_ok = is_finite(result.kutta_residual) &&
    result.kutta_residual <= kutta_tol
  checks.push({
    name: "kutta_condition",
    passed: kutta_ok,
    actual: result.kutta_residual,
    tolerance: kutta_tol,
    detail: "|gamma_upper_TE + gamma_lower_TE| trailing-edge regularity",
  })

  // 4. Kutta-Joukowski circulation vs surface pressure lift consistency
  let beta = (1.0 - result.conditions.mach * result.conditions.mach).sqrt()
  let expected_cl_circ = match result.conditions.compressibility {
    Incompressible => result.cl_circulation
    PrandtlGlauert => result.cl_circulation / beta
    KarmanTsien => result.cl_circulation / beta
  }
  let kj_tol = match result.conditions.compressibility {
    KarmanTsien if result.conditions.mach > 0.05 => 0.12
    _ => 0.035
  }
  let kj_err = (result.cl - expected_cl_circ).abs()
  checks.push({
    name: "kutta_joukowski_consistency",
    passed: is_finite(kj_err) && kj_err <= kj_tol,
    actual: kj_err,
    tolerance: kj_tol,
    detail: "|Cl_pressure - Cl_circulation| surface integral vs Kelvin theorem",
  })

  // 5. Discrete d'Alembert zero-drag check in potential pressure integration
  let dalembert_tol = if result.conditions.viscous && result.conditions.coupled {
    0.04
  } else {
    0.025
  }
  let dal_err = result.cd_inviscid_residual.abs()
  checks.push({
    name: "dalembert_inviscid_drag",
    passed: is_finite(dal_err) && dal_err <= dalembert_tol,
    actual: dal_err,
    tolerance: dalembert_tol,
    detail: "|Cd_pressure_potential| discrete d'Alembert zero-drag bound",
  })

  // 6. Viscous physical invariants or inviscid Cp upper bound
  if result.conditions.viscous {
    let mut bl_ok = result.converged &&
      is_finite(result.cd) &&
      result.cd > 0.0 &&
      result.cd_friction > 0.0 &&
      result.cd_pressure >= 0.0 &&
      result.cd >= result.cd_friction - 1.0e-12
    if result.upper_bl is Some(ub) {
      if ub.te_h < 1.0 || ub.te_theta <= 0.0 {
        bl_ok = false
      }
    } else {
      bl_ok = false
    }
    if result.lower_bl is Some(lb) {
      if lb.te_h < 1.0 || lb.te_theta <= 0.0 {
        bl_ok = false
      }
    } else {
      bl_ok = false
    }
    checks.push({
      name: "viscous_physical_invariants",
      passed: bl_ok,
      actual: result.cd,
      tolerance: 0.0,
      detail: "converged VII, Cd = Cd_f + Cd_p >= Cd_f > 0, positive theta and H >= 1.0",
    })
  } else {
    let mut max_cp = -1.0e30
    for nd in result.nodes {
      if nd.cp_incompressible > max_cp {
        max_cp = nd.cp_incompressible
      }
    }
    let inv_ok = is_finite(max_cp) && max_cp <= 1.0 + 1.0e-9 && result.cd == 0.0
    checks.push({
      name: "inviscid_stagnation_bound",
      passed: inv_ok,
      actual: max_cp,
      tolerance: 1.0,
      detail: "max incompressible Cp <= 1.0 (Bernoulli stagnation limit) and Cd == 0",
    })
  }

  let all_passed = checks.iter().all(c => c.passed)
  {
    airfoil_name: result.airfoil_name,
    alpha_deg: result.conditions.alpha_deg,
    all_passed,
    checks,
  }
}

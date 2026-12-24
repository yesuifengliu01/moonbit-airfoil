///|
/// Run an angle-of-attack polar sweep from `alpha_start_deg` to `alpha_end_deg`
/// in increments of `alpha_step_deg`, factoring the panel influence matrix once.
/// Extracts `Cl_max`, `Cd_min`, `(L/D)_max`, `alpha_{L=0}`, `dCl/dalpha`, `x_ac`, and `Cm_ac`.
pub fn run_polar_sweep(
  airfoil : Airfoil,
  base_conditions : FlowConditions,
  alpha_start_deg : Double,
  alpha_end_deg : Double,
  alpha_step_deg : Double,
) -> PolarTable raise AirfoilError {
  if !is_finite(alpha_start_deg) ||
    !is_finite(alpha_end_deg) ||
    !is_finite(alpha_step_deg) {
    raise InvalidParameter("polar sweep angles must be finite")
  }
  if alpha_step_deg <= 0.0 {
    raise InvalidParameter("alpha_step_deg must be strictly positive")
  }
  if alpha_end_deg < alpha_start_deg {
    raise InvalidParameter("alpha_end_deg must be >= alpha_start_deg")
  }
  let n_steps = ((alpha_end_deg - alpha_start_deg) / alpha_step_deg + 1.0e-9)
    .floor()
    .to_int() +
    1
  if n_steps > 201 {
    raise InvalidParameter(
      "polar sweep exceeds 201 points; increase alpha_step_deg",
    )
  }
  let solver = PanelSolver::build(airfoil)
  let pts : Array[PolarPoint] = []
  for k in 0..<n_steps {
    let alpha_deg = alpha_start_deg + k.to_double() * alpha_step_deg
    let cond : FlowConditions = { ..base_conditions, alpha_deg, }
    let res = solver.solve(cond)
    let xtr_u = match res.upper_bl {
      Some(b) => b.transition_x
      None => None
    }
    let xtr_l = match res.lower_bl {
      Some(b) => b.transition_x
      None => None
    }
    let sep_u = match res.upper_bl {
      Some(b) => b.separation_x
      None => None
    }
    let sep_l = match res.lower_bl {
      Some(b) => b.separation_x
      None => None
    }
    pts.push({
      alpha_deg,
      cl: res.cl,
      cd: res.cd,
      cd_friction: res.cd_friction,
      cd_pressure: res.cd_pressure,
      cm_quarter_chord: res.cm_quarter_chord,
      lift_to_drag: res.lift_to_drag,
      xtr_upper: xtr_u,
      xtr_lower: xtr_l,
      sep_upper: sep_u,
      sep_lower: sep_l,
      cp_min: res.cp_min,
      converged: res.converged,
    })
  }
  // Extract extrema
  let mut cl_max : Double? = None
  let mut alpha_cl_max : Double? = None
  let mut cd_min : Double? = None
  let mut alpha_cd_min : Double? = None
  let mut ld_max : Double? = None
  let mut alpha_ld_max : Double? = None
  for p in pts {
    match cl_max {
      None => {
        cl_max = Some(p.cl)
        alpha_cl_max = Some(p.alpha_deg)
      }
      Some(best) =>
        if p.cl > best {
          cl_max = Some(p.cl)
          alpha_cl_max = Some(p.alpha_deg)
        }
    }
    if base_conditions.viscous && p.cd > 0.0 {
      match cd_min {
        None => {
          cd_min = Some(p.cd)
          alpha_cd_min = Some(p.alpha_deg)
        }
        Some(best) =>
          if p.cd < best {
            cd_min = Some(p.cd)
            alpha_cd_min = Some(p.alpha_deg)
          }
      }
      if p.lift_to_drag is Some(ld) {
        match ld_max {
          None => {
            ld_max = Some(ld)
            alpha_ld_max = Some(p.alpha_deg)
          }
          Some(best) =>
            if ld > best {
              ld_max = Some(ld)
              alpha_ld_max = Some(p.alpha_deg)
            }
        }
      }
    }
  }
  // Zero-lift angle via linear interpolation of sign crossing
  let mut alpha_zl : Double? = None
  for i in 0..<(pts.length() - 1) {
    let a = pts[i]
    let b = pts[i + 1]
    if (a.cl <= 0.0 && b.cl >= 0.0) || (a.cl >= 0.0 && b.cl <= 0.0) {
      let dcl = b.cl - a.cl
      if dcl.abs() > 1.0e-12 {
        alpha_zl = Some(
          a.alpha_deg + (0.0 - a.cl) / dcl * (b.alpha_deg - a.alpha_deg),
        )
        break
      }
    }
  }
  // Linear-region derivatives: Cl_alpha (per rad) and aerodynamic center x_ac = 0.25 - dCm/dCl
  let lin : Array[PolarPoint] = []
  for p in pts {
    if p.alpha_deg >= -4.0 && p.alpha_deg <= 6.0 {
      lin.push(p)
    }
  }
  let mut cl_alpha : Double? = None
  let mut x_ac : Double? = None
  let mut cm_ac : Double? = None
  if lin.length() >= 2 {
    let k_n = lin.length().to_double()
    let mut sum_a = 0.0
    let mut sum_cl = 0.0
    let mut sum_cm = 0.0
    for p in lin {
      sum_a += deg_to_rad(p.alpha_deg)
      sum_cl += p.cl
      sum_cm += p.cm_quarter_chord
    }
    let ma = sum_a / k_n
    let mcl = sum_cl / k_n
    let mcm = sum_cm / k_n
    let mut s_aa = 0.0
    let mut s_acl = 0.0
    let mut s_clcl = 0.0
    let mut s_clcm = 0.0
    for p in lin {
      let da = deg_to_rad(p.alpha_deg) - ma
      let dcl = p.cl - mcl
      let dcm = p.cm_quarter_chord - mcm
      s_aa += da * da
      s_acl += da * dcl
      s_clcl += dcl * dcl
      s_clcm += dcl * dcm
    }
    if s_aa > 1.0e-12 {
      cl_alpha = Some(s_acl / s_aa)
    }
    if s_clcl > 1.0e-12 {
      let dcm_dcl = s_clcm / s_clcl
      let ac = 0.25 - dcm_dcl
      x_ac = Some(ac)
      cm_ac = Some(mcm - dcm_dcl * mcl)
    }
  }
  {
    airfoil_name: airfoil.name,
    reynolds: base_conditions.reynolds,
    mach: base_conditions.mach,
    viscous: base_conditions.viscous,
    coupled: base_conditions.coupled,
    points: pts,
    cl_max,
    alpha_cl_max_deg: alpha_cl_max,
    cd_min,
    alpha_cd_min_deg: alpha_cd_min,
    ld_max,
    alpha_ld_max_deg: alpha_ld_max,
    alpha_zero_lift_deg: alpha_zl,
    cl_alpha_per_rad: cl_alpha,
    aerodynamic_center_x: x_ac,
    cm_ac,
  }
}

///|
/// Inverse angle-of-attack solver: find `alpha_deg` in `[alpha_min_deg, alpha_max_deg]`
/// achieving `cl == target_cl` within `tol` (XFOIL `CL` command equivalent).
pub fn solve_for_cl(
  airfoil : Airfoil,
  base_conditions : FlowConditions,
  target_cl : Double,
  alpha_min_deg~ : Double = -12.0,
  alpha_max_deg~ : Double = 16.0,
  tol~ : Double = 1.0e-4,
) -> AeroResult raise AirfoilError {
  if !is_finite(target_cl) || !is_finite(tol) || tol <= 0.0 {
    raise InvalidParameter("target_cl must be finite and tol > 0")
  }
  let solver = PanelSolver::build(airfoil)
  let mut lo = alpha_min_deg
  let mut hi = alpha_max_deg
  let r_lo = solver.solve({ ..base_conditions, alpha_deg: lo, })
  let r_hi = solver.solve({ ..base_conditions, alpha_deg: hi, })
  let f_lo = r_lo.cl - target_cl
  let f_hi = r_hi.cl - target_cl
  if f_lo.abs() <= tol {
    return r_lo
  }
  if f_hi.abs() <= tol {
    return r_hi
  }
  if f_lo * f_hi > 0.0 {
    raise ConvergenceError(
      "target_cl=" +
      target_cl.to_string() +
      " is not bracketed in [" +
      alpha_min_deg.to_string() +
      ", " +
      alpha_max_deg.to_string() +
      "] (Cl range [" +
      r_lo.cl.to_string() +
      ", " +
      r_hi.cl.to_string() +
      "])",
    )
  }
  let mut cur_lo = f_lo
  let mut best = r_lo
  for _ in 0..<40 {
    let mid = 0.5 * (lo + hi)
    let r_mid = solver.solve({ ..base_conditions, alpha_deg: mid, })
    best = r_mid
    let f_mid = r_mid.cl - target_cl
    if f_mid.abs() <= tol || (hi - lo).abs() < 1.0e-6 {
      return r_mid
    }
    if cur_lo * f_mid <= 0.0 {
      hi = mid
    } else {
      lo = mid
      cur_lo = f_mid
    }
  }
  best
}

///|
/// Compare a candidate polar against a baseline polar across matching angles of attack.
/// Suitable for aerodynamic CI regression gating.
pub fn compare_polars(
  baseline : PolarTable,
  candidate : PolarTable,
  tol_cl~ : Double = 0.02,
  tol_cd~ : Double = 0.002,
  tol_cm~ : Double = 0.01,
) -> PolarDiffReport raise AirfoilError {
  if tol_cl < 0.0 || tol_cd < 0.0 || tol_cm < 0.0 {
    raise InvalidParameter("comparison tolerances must be non-negative")
  }
  let rows : Array[PolarDiffRow] = []
  let mut max_dcl = 0.0
  let mut max_dcd = 0.0
  let mut max_dcm = 0.0
  let mut all_ok = true
  for bp in baseline.points {
    let mut matched : PolarPoint? = None
    for cp in candidate.points {
      if (cp.alpha_deg - bp.alpha_deg).abs() <= 1.0e-6 {
        matched = Some(cp)
        break
      }
    }
    if matched is Some(cp) {
      let dcl = cp.cl - bp.cl
      let dcd = cp.cd - bp.cd
      let dcm = cp.cm_quarter_chord - bp.cm_quarter_chord
      if dcl.abs() > max_dcl {
        max_dcl = dcl.abs()
      }
      if dcd.abs() > max_dcd {
        max_dcd = dcd.abs()
      }
      if dcm.abs() > max_dcm {
        max_dcm = dcm.abs()
      }
      let ok = dcl.abs() <= tol_cl && dcd.abs() <= tol_cd && dcm.abs() <= tol_cm
      if !ok {
        all_ok = false
      }
      rows.push({
        alpha_deg: bp.alpha_deg,
        delta_cl: dcl,
        delta_cd: dcd,
        delta_cm: dcm,
        passed: ok,
      })
    }
  }
  if rows.is_empty() {
    raise InvalidParameter(
      "baseline and candidate polars share no matching alpha values",
    )
  }
  {
    baseline_name: baseline.airfoil_name,
    candidate_name: candidate.airfoil_name,
    passed: all_ok,
    max_abs_delta_cl: max_dcl,
    max_abs_delta_cd: max_dcd,
    max_abs_delta_cm: max_dcm,
    tol_cl,
    tol_cd,
    tol_cm,
    rows,
  }
}

///|
/// Export a `PolarTable` in XFOIL-compatible fixed-column `.pol` text format.
pub fn PolarTable::to_xfoil_polar(self : PolarTable) -> String {
  let buf = StringBuilder()
  buf.write_string("\n       MoonBit Airfoil v0.1.0\n\n")
  buf.write_string(" Calculated polar for: " + self.airfoil_name + "\n\n")
  buf.write_string(
    " Mach =   " +
    fmt_fixed(self.mach, 3) +
    "     Re = " +
    fmt_fixed(self.reynolds / 1.0e6, 3) +
    " e 6\n\n",
  )
  buf.write_string(
    "   alpha    CL        CD       CDp       CM     Top_Xtr  Bot_Xtr\n",
  )
  buf.write_string(
    "  ------ -------- --------- --------- -------- -------- --------\n",
  )
  for p in self.points {
    let xu = match p.xtr_upper {
      Some(v) => v
      None => 1.0
    }
    let xl = match p.xtr_lower {
      Some(v) => v
      None => 1.0
    }
    buf.write_string(" ")
    buf.write_string(pad_left(fmt_fixed(p.alpha_deg, 3), 7))
    buf.write_string(" ")
    buf.write_string(pad_left(fmt_fixed(p.cl, 4), 8))
    buf.write_string(" ")
    buf.write_string(pad_left(fmt_fixed(p.cd, 5), 9))
    buf.write_string(" ")
    buf.write_string(pad_left(fmt_fixed(p.cd_pressure, 5), 9))
    buf.write_string(" ")
    buf.write_string(pad_left(fmt_fixed(p.cm_quarter_chord, 4), 8))
    buf.write_string(" ")
    buf.write_string(pad_left(fmt_fixed(xu, 4), 8))
    buf.write_string(" ")
    buf.write_string(pad_left(fmt_fixed(xl, 4), 8))
    buf.write_char('\n')
  }
  buf.to_string()
}

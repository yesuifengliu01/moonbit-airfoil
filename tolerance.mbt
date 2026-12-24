///|
/// Deterministic cross-backend bit-exact SplitMix64 pseudo-random number generator
/// for reproducible manufacturing tolerance and roughness Monte Carlo studies.
pub struct SplitMix64 {
  mut state : UInt64
}

///|
/// Initialize a SplitMix64 generator from a 64-bit seed.
pub fn SplitMix64::new(seed : UInt64) -> SplitMix64 {
  { state: seed, }
}

///|
/// Generate the next 64-bit unsigned integer.
pub fn SplitMix64::next_u64(self : SplitMix64) -> UInt64 {
  self.state = self.state + 0x9E3779B97F4A7C15UL
  let mut z = self.state
  z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9UL
  z = (z ^ (z >> 27)) * 0x94D049BB133111EBUL
  z ^ (z >> 31)
}

///|
/// Generate a uniform double in `[0.0, 1.0)` using the top 53 bits.
pub fn SplitMix64::next_uniform(self : SplitMix64) -> Double {
  let bits = self.next_u64() >> 11
  bits.to_double() / 9007199254740992.0
}

///|
/// Generate a standard normal variate `N(0, 1)` via Box-Muller transform.
pub fn SplitMix64::next_normal(self : SplitMix64) -> Double {
  let u1 = max_double(self.next_uniform(), 1.0e-15)
  let u2 = self.next_uniform()
  (-2.0 * @math.ln(u1)).sqrt() * @math.cos(2.0 * pi * u2)
}

///|
/// Manufacturing contour, rigging, turbulence, and leading-edge roughness tolerance budget.
#derive(Debug, ToJson)
pub(all) struct AeroToleranceBudget {
  thickness_sigma_frac : Double
  camber_sigma_frac : Double
  alpha_sigma_deg : Double
  ncrit_sigma : Double
  roughness_trip_prob : Double
  roughness_xtr : Double
}

///|
/// Standard aerospace composite-wing manufacturing & operational tolerance preset.
pub fn AeroToleranceBudget::standard() -> AeroToleranceBudget {
  {
    thickness_sigma_frac: 0.02,
    camber_sigma_frac: 0.03,
    alpha_sigma_deg: 0.25,
    ncrit_sigma: 1.5,
    roughness_trip_prob: 0.15,
    roughness_xtr: 0.08,
  }
}

///|
/// Validate all fields of `AeroToleranceBudget`.
pub fn AeroToleranceBudget::validate(
  self : AeroToleranceBudget,
) -> Unit raise AirfoilError {
  if !is_finite(self.thickness_sigma_frac) ||
    self.thickness_sigma_frac < 0.0 ||
    self.thickness_sigma_frac > 0.25 {
    raise InvalidParameter("thickness_sigma_frac must be in [0, 0.25]")
  }
  if !is_finite(self.camber_sigma_frac) ||
    self.camber_sigma_frac < 0.0 ||
    self.camber_sigma_frac > 0.35 {
    raise InvalidParameter("camber_sigma_frac must be in [0, 0.35]")
  }
  if !is_finite(self.alpha_sigma_deg) ||
    self.alpha_sigma_deg < 0.0 ||
    self.alpha_sigma_deg > 5.0 {
    raise InvalidParameter("alpha_sigma_deg must be in [0, 5.0]")
  }
  if !is_finite(self.ncrit_sigma) ||
    self.ncrit_sigma < 0.0 ||
    self.ncrit_sigma > 6.0 {
    raise InvalidParameter("ncrit_sigma must be in [0, 6.0]")
  }
  if !is_finite(self.roughness_trip_prob) ||
    self.roughness_trip_prob < 0.0 ||
    self.roughness_trip_prob > 1.0 {
    raise InvalidParameter("roughness_trip_prob must be in [0, 1]")
  }
  if !is_finite(self.roughness_xtr) ||
    self.roughness_xtr < 0.01 ||
    self.roughness_xtr > 1.0 {
    raise InvalidParameter("roughness_xtr must be in [0.01, 1.0]")
  }
}

///|
/// Single one-at-a-time (OAT) tolerance perturbation sensitivity record.
#derive(Debug, ToJson)
pub(all) struct ToleranceSensitivityItem {
  parameter : String
  perturbation_desc : String
  delta_cl_plus : Double
  delta_cl_minus : Double
  delta_cd_plus : Double
  delta_cd_minus : Double
  delta_ld_plus : Double
  delta_ld_minus : Double
  delta_cm_plus : Double
  delta_cm_minus : Double
  rss_cd_contribution : Double
  rss_ld_contribution : Double
}

///|
/// Summary of one-at-a-time RSS tolerance sensitivity analysis.
#derive(Debug, ToJson)
pub(all) struct ToleranceSensitivityReport {
  airfoil_name : String
  nominal_cl : Double
  nominal_cd : Double
  nominal_ld : Double
  nominal_cm : Double
  items : Array[ToleranceSensitivityItem]
  rss_cl_sigma : Double
  rss_cd_sigma : Double
  rss_ld_sigma : Double
  rss_cm_sigma : Double
  roughness_cd_penalty_pct : Double
  roughness_ld_loss_pct : Double
  dominant_cd_driver : String
}

///|
/// Empirical distribution summary for one aerodynamic metric across Monte Carlo trials.
#derive(Debug, ToJson)
pub(all) struct MetricDistribution {
  mean : Double
  std_dev : Double
  min_val : Double
  p10 : Double
  p50 : Double
  p90 : Double
  max_val : Double
}

///|
/// Summary of a deterministic SplitMix64 Monte Carlo manufacturing & roughness yield study.
#derive(Debug, ToJson)
pub(all) struct MonteCarloToleranceReport {
  airfoil_name : String
  seed : UInt64
  trials_requested : Int32
  trials_converged : Int32
  roughness_trip_count : Int32
  nominal_cl : Double
  nominal_cd : Double
  nominal_ld : Double
  nominal_cm : Double
  cl_dist : MetricDistribution
  cd_dist : MetricDistribution
  ld_dist : MetricDistribution
  cm_dist : MetricDistribution
  min_cl_spec : Double?
  max_cd_spec : Double?
  min_ld_spec : Double?
  yield_pass_count : Int32
  yield_pass_rate : Double
}

///|
fn summarize_distribution(values : Array[Double]) -> MetricDistribution {
  let n = values.length()
  if n == 0 {
    return {
      mean: 0.0,
      std_dev: 0.0,
      min_val: 0.0,
      p10: 0.0,
      p50: 0.0,
      p90: 0.0,
      max_val: 0.0,
    }
  }
  let sorted = values.copy()
  sorted.sort()
  let mut sum = 0.0
  for v in sorted {
    sum += v
  }
  let mean = sum / n.to_double()
  let mut var_sum = 0.0
  for v in sorted {
    let d = v - mean
    var_sum += d * d
  }
  let std_dev = if n > 1 { (var_sum / (n - 1).to_double()).sqrt() } else { 0.0 }
  fn percentile(p : Double) -> Double {
    if n == 1 {
      return sorted[0]
    }
    let pos = clamp_double(p, 0.0, 1.0) * (n - 1).to_double()
    let idx = pos.to_int()
    if idx >= n - 1 {
      return sorted[n - 1]
    }
    let frac = pos - idx.to_double()
    sorted[idx] + frac * (sorted[idx + 1] - sorted[idx])
  }
  {
    mean,
    std_dev,
    min_val: sorted[0],
    p10: percentile(0.10),
    p50: percentile(0.50),
    p90: percentile(0.90),
    max_val: sorted[n - 1],
  }
}

///|
/// Run a One-At-A-Time (OAT) manufacturing, rigging, turbulence, and leading-edge
/// roughness sensitivity & RSS tolerance analysis on `airfoil` at `conditions`.
pub fn run_tolerance_sensitivity(
  airfoil : Airfoil,
  conditions : FlowConditions,
  budget~ : AeroToleranceBudget = AeroToleranceBudget::standard(),
) -> ToleranceSensitivityReport raise AirfoilError {
  conditions.validate()
  budget.validate()
  if !conditions.viscous {
    raise InvalidParameter(
      "tolerance sensitivity requires viscous FlowConditions",
    )
  }
  let nom = analyze(airfoil, conditions)
  let nom_ld = if nom.cd > 1.0e-9 { nom.cl / nom.cd } else { 0.0 }
  let items : Array[ToleranceSensitivityItem] = []

  fn eval_pair(
    name : String,
    desc : String,
    plus_res : AeroResult,
    minus_res : AeroResult,
  ) -> ToleranceSensitivityItem {
    let ld_p = if plus_res.cd > 1.0e-9 {
      plus_res.cl / plus_res.cd
    } else {
      0.0
    }
    let ld_m = if minus_res.cd > 1.0e-9 {
      minus_res.cl / minus_res.cd
    } else {
      0.0
    }
    let dcl_p = plus_res.cl - nom.cl
    let dcl_m = minus_res.cl - nom.cl
    let dcd_p = plus_res.cd - nom.cd
    let dcd_m = minus_res.cd - nom.cd
    let dld_p = ld_p - nom_ld
    let dld_m = ld_m - nom_ld
    let dcm_p = plus_res.cm_quarter_chord - nom.cm_quarter_chord
    let dcm_m = minus_res.cm_quarter_chord - nom.cm_quarter_chord
    let rss_cd = 0.5 * (dcd_p.abs() + dcd_m.abs())
    let rss_ld = 0.5 * (dld_p.abs() + dld_m.abs())
    {
      parameter: name,
      perturbation_desc: desc,
      delta_cl_plus: dcl_p,
      delta_cl_minus: dcl_m,
      delta_cd_plus: dcd_p,
      delta_cd_minus: dcd_m,
      delta_ld_plus: dld_p,
      delta_ld_minus: dld_m,
      delta_cm_plus: dcm_p,
      delta_cm_minus: dcm_m,
      rss_cd_contribution: rss_cd,
      rss_ld_contribution: rss_ld,
    }
  }

  // 1. Thickness tolerance
  if budget.thickness_sigma_frac > 0.0 {
    let fp = airfoil.scale_thickness_camber(
      thickness_scale=1.0 + budget.thickness_sigma_frac,
    )
    let fm = airfoil.scale_thickness_camber(
      thickness_scale=max_double(0.5, 1.0 - budget.thickness_sigma_frac),
    )
    items.push(
      eval_pair(
        "thickness",
        "+/-" + (budget.thickness_sigma_frac * 100.0).to_string() + "% t/c",
        analyze(fp, conditions),
        analyze(fm, conditions),
      ),
    )
  }

  // 2. Camber tolerance
  if budget.camber_sigma_frac > 0.0 {
    let fp = airfoil.scale_thickness_camber(
      camber_scale=1.0 + budget.camber_sigma_frac,
    )
    let fm = airfoil.scale_thickness_camber(
      camber_scale=max_double(0.0, 1.0 - budget.camber_sigma_frac),
    )
    items.push(
      eval_pair(
        "camber",
        "+/-" + (budget.camber_sigma_frac * 100.0).to_string() + "% camber",
        analyze(fp, conditions),
        analyze(fm, conditions),
      ),
    )
  }

  // Reuse nominal PanelSolver for alpha, Ncrit, and roughness perturbations
  let nom_solver = PanelSolver::build(airfoil)

  // 3. Rigging incidence alpha tolerance
  if budget.alpha_sigma_deg > 0.0 {
    let rp = nom_solver.solve({
      ..conditions,
      alpha_deg: conditions.alpha_deg + budget.alpha_sigma_deg,
    })
    let rm = nom_solver.solve({
      ..conditions,
      alpha_deg: conditions.alpha_deg - budget.alpha_sigma_deg,
    })
    items.push(
      eval_pair(
        "alpha_rigging",
        "+/-" + budget.alpha_sigma_deg.to_string() + " deg",
        rp,
        rm,
      ),
    )
  }

  // 4. Surface finish / turbulence Ncrit tolerance
  if budget.ncrit_sigma > 0.0 {
    let np_val = clamp_double(conditions.ncrit + budget.ncrit_sigma, 0.5, 15.5)
    let nm_val = clamp_double(conditions.ncrit - budget.ncrit_sigma, 0.5, 15.5)
    let rp = nom_solver.solve({ ..conditions, ncrit: np_val, })
    let rm = nom_solver.solve({ ..conditions, ncrit: nm_val, })
    items.push(
      eval_pair(
        "ncrit_turbulence",
        "+/-" + budget.ncrit_sigma.to_string() + " Ncrit",
        rp,
        rm,
      ),
    )
  }

  // 5. Leading-edge roughness / bug-strike worst-case trip check
  let rough_res = nom_solver.solve({
    ..conditions,
    xtr_upper: min_double(conditions.xtr_upper, budget.roughness_xtr),
    xtr_lower: min_double(conditions.xtr_lower, budget.roughness_xtr),
  })
  let rough_ld = if rough_res.cd > 1.0e-9 {
    rough_res.cl / rough_res.cd
  } else {
    0.0
  }
  let rough_cd_pct = if nom.cd > 1.0e-9 {
    (rough_res.cd - nom.cd) / nom.cd * 100.0
  } else {
    0.0
  }
  let rough_ld_loss_pct = if nom_ld.abs() > 1.0e-9 {
    (nom_ld - rough_ld) / nom_ld * 100.0
  } else {
    0.0
  }

  let mut sum_cl_sq = 0.0
  let mut sum_cd_sq = 0.0
  let mut sum_ld_sq = 0.0
  let mut sum_cm_sq = 0.0
  let mut dom_name = "none"
  let mut dom_val = -1.0
  for it in items {
    let s_cl = 0.5 * (it.delta_cl_plus.abs() + it.delta_cl_minus.abs())
    let s_cm = 0.5 * (it.delta_cm_plus.abs() + it.delta_cm_minus.abs())
    sum_cl_sq += s_cl * s_cl
    sum_cd_sq += it.rss_cd_contribution * it.rss_cd_contribution
    sum_ld_sq += it.rss_ld_contribution * it.rss_ld_contribution
    sum_cm_sq += s_cm * s_cm
    if it.rss_cd_contribution > dom_val {
      dom_val = it.rss_cd_contribution
      dom_name = it.parameter
    }
  }
  {
    airfoil_name: airfoil.name,
    nominal_cl: nom.cl,
    nominal_cd: nom.cd,
    nominal_ld: nom_ld,
    nominal_cm: nom.cm_quarter_chord,
    items,
    rss_cl_sigma: sum_cl_sq.sqrt(),
    rss_cd_sigma: sum_cd_sq.sqrt(),
    rss_ld_sigma: sum_ld_sq.sqrt(),
    rss_cm_sigma: sum_cm_sq.sqrt(),
    roughness_cd_penalty_pct: rough_cd_pct,
    roughness_ld_loss_pct: rough_ld_loss_pct,
    dominant_cd_driver: dom_name,
  }
}

///|
/// Run a deterministic SplitMix64 Monte Carlo manufacturing, rigging, turbulence,
/// and leading-edge roughness qualification study on `airfoil`.
///
/// Produces bit-exact identical statistics across JS, Wasm-GC, and Native backends for
/// the same `seed`.
pub fn run_monte_carlo_tolerance(
  airfoil : Airfoil,
  conditions : FlowConditions,
  budget~ : AeroToleranceBudget = AeroToleranceBudget::standard(),
  n_trials~ : Int32 = 30,
  seed~ : UInt64 = 0x517CC1B727220A95UL,
  min_cl_spec~ : Double? = None,
  max_cd_spec~ : Double? = None,
  min_ld_spec~ : Double? = None,
) -> MonteCarloToleranceReport raise AirfoilError {
  conditions.validate()
  budget.validate()
  if !conditions.viscous {
    raise InvalidParameter(
      "Monte Carlo tolerance study requires viscous FlowConditions",
    )
  }
  if n_trials < 5 || n_trials > 500 {
    raise InvalidParameter("n_trials must be in [5, 500]")
  }
  let nom = analyze(airfoil, conditions)
  let nom_ld = if nom.cd > 1.0e-9 { nom.cl / nom.cd } else { 0.0 }
  let rng = SplitMix64::new(seed)

  let cls : Array[Double] = []
  let cds : Array[Double] = []
  let lds : Array[Double] = []
  let cms : Array[Double] = []
  let mut converged_count = 0
  let mut rough_count = 0
  let mut pass_count = 0

  for _ in 0..<n_trials {
    let t_scale = clamp_double(
      1.0 + budget.thickness_sigma_frac * rng.next_normal(),
      0.7,
      1.3,
    )
    let c_scale = clamp_double(
      1.0 + budget.camber_sigma_frac * rng.next_normal(),
      0.5,
      1.5,
    )
    let da = clamp_double(budget.alpha_sigma_deg * rng.next_normal(), -3.0, 3.0)
    let dn = budget.ncrit_sigma * rng.next_normal()
    let is_rough = rng.next_uniform() < budget.roughness_trip_prob
    if is_rough {
      rough_count += 1
    }
    let xtr_u = if is_rough {
      min_double(conditions.xtr_upper, budget.roughness_xtr)
    } else {
      conditions.xtr_upper
    }
    let xtr_l = if is_rough {
      min_double(conditions.xtr_lower, budget.roughness_xtr)
    } else {
      conditions.xtr_lower
    }
    let trial_cond : FlowConditions = {
      ..conditions,
      alpha_deg: clamp_double(conditions.alpha_deg + da, -20.0, 20.0),
      ncrit: clamp_double(conditions.ncrit + dn, 1.0, 15.0),
      xtr_upper: xtr_u,
      xtr_lower: xtr_l,
    }
    let trial_res = try {
      let trial_foil = airfoil.scale_thickness_camber(
        thickness_scale=t_scale,
        camber_scale=c_scale,
      )
      Some(analyze(trial_foil, trial_cond))
    } catch {
      _ => None
    }
    if trial_res is Some(r) && r.converged && is_finite(r.cd) && r.cd > 1.0e-6 {
      let ld = r.cl / r.cd
      cls.push(r.cl)
      cds.push(r.cd)
      lds.push(ld)
      cms.push(r.cm_quarter_chord)
      converged_count += 1
      let mut ok = true
      if min_cl_spec is Some(v) && r.cl < v {
        ok = false
      }
      if max_cd_spec is Some(v) && r.cd > v {
        ok = false
      }
      if min_ld_spec is Some(v) && ld < v {
        ok = false
      }
      if ok {
        pass_count += 1
      }
    }
  }

  let yield_rate = if converged_count > 0 {
    pass_count.to_double() / converged_count.to_double()
  } else {
    0.0
  }
  {
    airfoil_name: airfoil.name,
    seed,
    trials_requested: n_trials,
    trials_converged: converged_count,
    roughness_trip_count: rough_count,
    nominal_cl: nom.cl,
    nominal_cd: nom.cd,
    nominal_ld: nom_ld,
    nominal_cm: nom.cm_quarter_chord,
    cl_dist: summarize_distribution(cls),
    cd_dist: summarize_distribution(cds),
    ld_dist: summarize_distribution(lds),
    cm_dist: summarize_distribution(cms),
    min_cl_spec,
    max_cd_spec,
    min_ld_spec,
    yield_pass_count: pass_count,
    yield_pass_rate: yield_rate,
  }
}

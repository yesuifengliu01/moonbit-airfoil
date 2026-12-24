///|
/// Structured error type for airfoil parsing, geometry validation, and aerodynamic solving.
#derive(Debug, Eq, ToJson)
pub(all) suberror AirfoilError {
  ParseError(Int32, String)
  GeometryError(String)
  InvalidParameter(String)
  SingularSystem(String)
  ConvergenceError(String)
}

///|
/// Two-dimensional point in chord-normalized airfoil coordinates.
#derive(Debug, Eq, ToJson)
pub(all) struct Point2D {
  x : Double
  y : Double
}

///|
/// Detected or requested airfoil coordinate file convention.
#derive(Debug, Eq, ToJson)
pub(all) enum DatFormat {
  Selig
  Lednicer
}

///|
/// Compressibility model applied to surface pressure coefficients.
#derive(Debug, Eq, ToJson)
pub(all) enum CompressibilityModel {
  Incompressible
  PrandtlGlauert
  KarmanTsien
}

///|
/// Boundary-layer regime at a surface station.
#derive(Debug, Eq, ToJson)
pub(all) enum BoundaryLayerRegime {
  Stagnation
  Laminar
  Transition
  Turbulent
  Separated
}

///|
/// Airfoil contour ordered counter-clockwise in Selig convention:
/// upper trailing edge -> upper surface -> leading edge -> lower surface -> lower trailing edge.
#derive(Debug, Eq, ToJson)
pub(all) struct Airfoil {
  name : String
  points : Array[Point2D]
}

///|
/// Geometric quality metrics computed from an airfoil contour.
#derive(Debug, ToJson)
pub(all) struct AirfoilMetrics {
  name : String
  point_count : Int32
  panel_count : Int32
  chord : Double
  max_thickness : Double
  max_thickness_x : Double
  max_camber : Double
  max_camber_x : Double
  leading_edge_radius : Double
  trailing_edge_gap : Double
  trailing_edge_angle_deg : Double
  enclosed_area : Double
  is_closed : Bool
  min_panel_length : Double
  max_panel_length : Double
}

///|
/// Geometry diagnostic issue reported during preflight validation.
#derive(Debug, Eq, ToJson)
pub(all) struct ValidationIssue {
  code : String
  severity : String
  message : String
}

///|
/// Geometry preflight validation report.
#derive(Debug, ToJson)
pub(all) struct ValidationReport {
  valid : Bool
  issues : Array[ValidationIssue]
  metrics : AirfoilMetrics?
}

///|
/// Laminar-to-turbulent transition prediction model.
#derive(Debug, Eq, ToJson)
pub(all) enum TransitionModel {
  /// Drela-Giles (1987) spatial e^N envelope amplification model controlled by `ncrit`.
  EnEnvelope
  /// Michel (1951) algebraic empirical transition correlation.
  Michel
}

///|
/// Convert freestream turbulence intensity `tu_percent` (e.g. `0.07` for 0.07% clean tunnel)
/// to XFOIL/Mack critical amplification factor `N_crit = -8.43 - 2.4 * ln(Tu)`.
pub fn ncrit_from_turbulence(tu_percent : Double) -> Double raise AirfoilError {
  if !is_finite(tu_percent) || tu_percent <= 1.0e-5 || tu_percent > 10.0 {
    raise InvalidParameter("tu_percent must lie in (1e-5, 10.0]")
  }
  let tu = tu_percent / 100.0
  clamp_double(-8.43 - 2.4 * @math.ln(tu), 0.1, 16.0)
}

///|
/// Freestream and viscous solver configuration for an aerodynamic evaluation.
#derive(Debug, ToJson)
pub(all) struct FlowConditions {
  alpha_deg : Double
  reynolds : Double
  mach : Double
  viscous : Bool
  coupled : Bool
  xtr_upper : Double
  xtr_lower : Double
  ncrit : Double
  transition_model : TransitionModel
  compressibility : CompressibilityModel
  max_viscous_iter : Int32
  relaxation : Double
}

///|
/// Default inviscid incompressible flow condition at the requested angle of attack.
pub fn FlowConditions::inviscid(alpha_deg : Double) -> FlowConditions {
  {
    alpha_deg,
    reynolds: 1.0e6,
    mach: 0.0,
    viscous: false,
    coupled: false,
    xtr_upper: 1.0,
    xtr_lower: 1.0,
    ncrit: 9.0,
    transition_model: EnEnvelope,
    compressibility: Incompressible,
    max_viscous_iter: 1,
    relaxation: 0.4,
  }
}

///|
/// Default viscous coupled flow condition (XFOIL-style free e^N transition with `ncrit = 9.0`).
pub fn FlowConditions::viscous(
  alpha_deg : Double,
  reynolds : Double,
  mach~ : Double = 0.0,
  coupled~ : Bool = true,
  xtr_upper~ : Double = 1.0,
  xtr_lower~ : Double = 1.0,
  ncrit~ : Double = 9.0,
  transition_model~ : TransitionModel = EnEnvelope,
  compressibility~ : CompressibilityModel = KarmanTsien,
) -> FlowConditions {
  let comp = if mach == 0.0 { Incompressible } else { compressibility }
  {
    alpha_deg,
    reynolds,
    mach,
    viscous: true,
    coupled,
    xtr_upper,
    xtr_lower,
    ncrit,
    transition_model,
    compressibility: comp,
    max_viscous_iter: 20,
    relaxation: 0.45,
  }
}

///|
/// Single panel node solution from the linear-vorticity streamfunction method.
#derive(Debug, ToJson)
pub(all) struct NodeAero {
  index : Int32
  x : Double
  y : Double
  s : Double
  gamma : Double
  ue : Double
  cp_incompressible : Double
  cp : Double
}

///|
/// Single boundary-layer station along the upper or lower surface from stagnation to TE.
#derive(Debug, ToJson)
pub(all) struct BoundaryLayerStation {
  s : Double
  x : Double
  y : Double
  ue : Double
  theta : Double
  delta_star : Double
  h : Double
  cf : Double
  re_theta : Double
  regime : BoundaryLayerRegime
}

///|
/// Integral boundary-layer summary for one surface (upper or lower).
#derive(Debug, ToJson)
pub(all) struct SurfaceBoundaryLayer {
  surface : String
  stations : Array[BoundaryLayerStation]
  transition_x : Double?
  transition_s : Double?
  forced_trip : Bool
  laminar_separation_bubble : Bool
  separation_x : Double?
  te_theta : Double
  te_delta_star : Double
  te_h : Double
  te_ue : Double
  max_n_factor : Double
  cd_squire_young : Double
  cd_friction : Double
}

///|
/// Full aerodynamic solution at a single flow condition.
#derive(Debug, ToJson)
pub(all) struct AeroResult {
  airfoil_name : String
  conditions : FlowConditions
  cl : Double
  cl_inviscid : Double
  cl_circulation : Double
  cd : Double
  cd_friction : Double
  cd_pressure : Double
  cd_inviscid_residual : Double
  cm_quarter_chord : Double
  center_of_pressure_x : Double?
  lift_to_drag : Double?
  stagnation_x : Double
  stagnation_y : Double
  cp_min : Double
  cp_min_x : Double
  critical_mach : Double?
  psi0 : Double
  streamfunction_residual : Double
  kutta_residual : Double
  viscous_iterations : Int32
  converged : Bool
  nodes : Array[NodeAero]
  upper_bl : SurfaceBoundaryLayer?
  lower_bl : SurfaceBoundaryLayer?
}

///|
/// Compact aerodynamic polar entry at a single angle of attack.
#derive(Debug, ToJson)
pub(all) struct PolarPoint {
  alpha_deg : Double
  cl : Double
  cd : Double
  cd_friction : Double
  cd_pressure : Double
  cm_quarter_chord : Double
  lift_to_drag : Double?
  xtr_upper : Double?
  xtr_lower : Double?
  sep_upper : Double?
  sep_lower : Double?
  cp_min : Double
  converged : Bool
}

///|
/// Complete aerodynamic polar table with extracted performance derivatives.
#derive(Debug, ToJson)
pub(all) struct PolarTable {
  airfoil_name : String
  reynolds : Double
  mach : Double
  viscous : Bool
  coupled : Bool
  points : Array[PolarPoint]
  cl_max : Double?
  alpha_cl_max_deg : Double?
  cd_min : Double?
  alpha_cd_min_deg : Double?
  ld_max : Double?
  alpha_ld_max_deg : Double?
  alpha_zero_lift_deg : Double?
  cl_alpha_per_rad : Double?
  aerodynamic_center_x : Double?
  cm_ac : Double?
}

///|
/// Single physics or mathematical conservation audit check.
#derive(Debug, ToJson)
pub(all) struct AuditCheck {
  name : String
  passed : Bool
  actual : Double
  tolerance : Double
  detail : String
}

///|
/// Independent six-check physics conservation audit certificate.
#derive(Debug, ToJson)
pub(all) struct AeroAuditCertificate {
  airfoil_name : String
  alpha_deg : Double
  all_passed : Bool
  checks : Array[AuditCheck]
}

///|
/// Per-angle difference row between baseline and candidate polars.
#derive(Debug, ToJson)
pub(all) struct PolarDiffRow {
  alpha_deg : Double
  delta_cl : Double
  delta_cd : Double
  delta_cm : Double
  passed : Bool
}

///|
/// Regression comparison report between baseline and candidate polars.
#derive(Debug, ToJson)
pub(all) struct PolarDiffReport {
  baseline_name : String
  candidate_name : String
  passed : Bool
  max_abs_delta_cl : Double
  max_abs_delta_cd : Double
  max_abs_delta_cm : Double
  tol_cl : Double
  tol_cd : Double
  tol_cm : Double
  rows : Array[PolarDiffRow]
}

///|
/// Analytical conformal-mapping solution at a single angle on a Joukowsky airfoil.
#derive(Debug, ToJson)
pub(all) struct JoukowskyExact {
  cl : Double
  cm_quarter_chord : Double
  points : Array[Point2D]
  ue : Array[Double]
  cp : Array[Double]
}

///|
let pi : Double = @math.PI

///|
fn is_finite(x : Double) -> Bool {
  !x.is_nan() && !x.is_inf()
}

///|
/// Convert degrees to radians.
pub fn deg_to_rad(deg : Double) -> Double {
  deg * pi / 180.0
}

///|
/// Convert radians to degrees.
pub fn rad_to_deg(rad : Double) -> Double {
  rad * 180.0 / pi
}

///|
fn hypot2(dx : Double, dy : Double) -> Double {
  (dx * dx + dy * dy).sqrt()
}

///|
fn clamp_double(x : Double, lo : Double, hi : Double) -> Double {
  if x < lo {
    lo
  } else if x > hi {
    hi
  } else {
    x
  }
}

///|
fn max_double(a : Double, b : Double) -> Double {
  if a > b {
    a
  } else {
    b
  }
}

///|
fn min_double(a : Double, b : Double) -> Double {
  if a < b {
    a
  } else {
    b
  }
}

///|
/// Compute the Euclidean distance between two 2D points.
pub fn Point2D::distance(self : Point2D, other : Point2D) -> Double {
  hypot2(self.x - other.x, self.y - other.y)
}

///|
/// Validate basic finite parameter ranges on a FlowConditions instance.
pub fn FlowConditions::validate(
  self : FlowConditions,
) -> Unit raise AirfoilError {
  if !is_finite(self.alpha_deg) ||
    self.alpha_deg < -45.0 ||
    self.alpha_deg > 45.0 {
    raise InvalidParameter(
      "alpha_deg must be finite and within [-45, 45], got " +
      self.alpha_deg.to_string(),
    )
  }
  if !is_finite(self.reynolds) ||
    self.reynolds < 1.0e3 ||
    self.reynolds > 1.0e10 {
    raise InvalidParameter(
      "reynolds must be finite and within [1e3, 1e10], got " +
      self.reynolds.to_string(),
    )
  }
  if !is_finite(self.mach) || self.mach < 0.0 || self.mach >= 0.92 {
    raise InvalidParameter(
      "mach must be subsonic in [0.0, 0.92), got " + self.mach.to_string(),
    )
  }
  if !is_finite(self.xtr_upper) || self.xtr_upper < 0.0 || self.xtr_upper > 1.0 {
    raise InvalidParameter("xtr_upper must lie in [0.0, 1.0]")
  }
  if !is_finite(self.xtr_lower) || self.xtr_lower < 0.0 || self.xtr_lower > 1.0 {
    raise InvalidParameter("xtr_lower must lie in [0.0, 1.0]")
  }
  if !is_finite(self.ncrit) || self.ncrit < 0.1 || self.ncrit > 16.0 {
    raise InvalidParameter("ncrit must lie in [0.1, 16.0]")
  }
  let _ = clamp_double(self.relaxation, 0.05, 1.0)
  let _ = max_double(self.mach, min_double(self.xtr_upper, self.xtr_lower))
  if self.max_viscous_iter < 1 || self.max_viscous_iter > 100 {
    raise InvalidParameter("max_viscous_iter must be in [1, 100]")
  }
  if !is_finite(self.relaxation) ||
    self.relaxation <= 0.0 ||
    self.relaxation > 1.0 {
    raise InvalidParameter("relaxation must lie in (0.0, 1.0]")
  }
}

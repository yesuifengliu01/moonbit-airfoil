///|
/// Parse an optional numeric field from a JSON object map.
fn opt_num(
  fields : Map[String, Json],
  key : String,
  default : Double,
) -> Double raise AirfoilError {
  match fields.get(key) {
    None | Some(Null) => default
    Some(Number(v, ..)) =>
      if is_finite(v) {
        v
      } else {
        raise InvalidParameter("non-finite JSON number for " + key)
      }
    _ => raise InvalidParameter("expected JSON number for " + key)
  }
}

///|
/// Parse an optional boolean field from a JSON object map.
fn opt_bool(
  fields : Map[String, Json],
  key : String,
  default : Bool,
) -> Bool raise AirfoilError {
  match fields.get(key) {
    None | Some(Null) => default
    Some(True) => true
    Some(False) => false
    _ => raise InvalidParameter("expected JSON boolean for " + key)
  }
}

///|
/// Parse an optional integer field from a JSON object map.
fn opt_int(
  fields : Map[String, Json],
  key : String,
  default : Int32,
) -> Int32 raise AirfoilError {
  match fields.get(key) {
    None | Some(Null) => default
    Some(Number(v, ..)) => {
      if !is_finite(v) || (v - v.round()).abs() > 1.0e-9 {
        raise InvalidParameter("expected integer JSON number for " + key)
      }
      v.round().to_int()
    }
    _ => raise InvalidParameter("expected JSON integer for " + key)
  }
}

///|
/// Parse an optional string field from a JSON object map.
fn opt_str(
  fields : Map[String, Json],
  key : String,
  default : String,
) -> String raise AirfoilError {
  match fields.get(key) {
    None | Some(Null) => default
    Some(String(s)) => s
    _ => raise InvalidParameter("expected JSON string for " + key)
  }
}

///|
/// Parse an options JSON object string (empty string means `{}`).
fn parse_options_map(text : String) -> Map[String, Json] raise AirfoilError {
  let trimmed = trim_ascii(strip_single_bom(text))
  if trimmed.is_empty() {
    return Map([])
  }
  let parsed = @json.parse(trimmed) catch {
    _ => raise InvalidParameter("invalid options JSON")
  }
  match parsed {
    Object(fields) => fields
    _ => raise InvalidParameter("options JSON must be an object")
  }
}

///|
/// Resolve an airfoil source string: either a built-in benchmark / NACA code
/// (single token with no newline) or a full Selig/Lednicer `.dat` coordinate file.
/// Optionally applies cosine repaneling and plain flap deflection from `fields`.
fn resolve_airfoil(
  source_text : String,
  fields : Map[String, Json],
) -> (Airfoil, String) raise AirfoilError {
  let clean = strip_single_bom(source_text)
  let trimmed = trim_ascii(clean)
  if trimmed.is_empty() {
    raise InvalidParameter("airfoil source must not be empty")
  }
  let has_newline = trimmed.contains("\n") || trimmed.contains("\r")
  let n_panels = opt_int(fields, "n_panels", 140)
  let (base, source_kind) = if !has_newline {
    (benchmark_airfoil(trimmed, n_panels~), "benchmark")
  } else {
    let (foil, fmt) = Airfoil::from_dat(clean)
    let fmt_str = match fmt {
      Selig => "selig_dat"
      Lednicer => "lednicer_dat"
    }
    let normalized = foil.normalize_chord()
    let repaneled = if fields.contains("n_panels") {
      normalized.repanel_cosine(n_panels)
    } else {
      normalized
    }
    (repaneled, fmt_str)
  }
  let flap_deg = opt_num(fields, "flap_deg", 0.0)
  let final_foil = if flap_deg.abs() > 1.0e-9 {
    let hinge_x = opt_num(fields, "flap_hinge_x", 0.75)
    base.deflect_flap(hinge_x, flap_deg)
  } else {
    base
  }
  (final_foil, source_kind)
}

///|
/// Parse `FlowConditions` from JSON options object.
fn flow_from_options(
  fields : Map[String, Json],
) -> FlowConditions raise AirfoilError {
  let alpha_deg = opt_num(fields, "alpha_deg", 0.0)
  let reynolds = opt_num(fields, "reynolds", 1.0e6)
  let mach = opt_num(fields, "mach", 0.0)
  let viscous = opt_bool(fields, "viscous", true)
  let coupled = opt_bool(fields, "coupled", true)
  let xtr_upper = opt_num(fields, "xtr_upper", 1.0)
  let xtr_lower = opt_num(fields, "xtr_lower", 1.0)
  let comp_str = opt_str(
    fields,
    "compressibility",
    if mach == 0.0 {
      "incompressible"
    } else {
      "karman_tsien"
    },
  ).to_lower()
  let compressibility : CompressibilityModel = match comp_str {
    "incompressible" => Incompressible
    "prandtl_glauert" | "pg" => PrandtlGlauert
    "karman_tsien" | "kt" => KarmanTsien
    _ => raise InvalidParameter("unknown compressibility model: " + comp_str)
  }
  let max_viscous_iter = opt_int(fields, "max_viscous_iter", 20)
  let relaxation = opt_num(fields, "relaxation", 0.45)
  let ncrit = opt_num(fields, "ncrit", 9.0)
  let trans_str = opt_str(fields, "transition_model", "en").to_lower()
  let transition_model : TransitionModel = match trans_str {
    "en" | "en_envelope" | "drela" => EnEnvelope
    "michel" => Michel
    _ => raise InvalidParameter("unknown transition model: " + trans_str)
  }
  let cond : FlowConditions = {
    alpha_deg,
    reynolds,
    mach,
    viscous,
    coupled,
    xtr_upper,
    xtr_lower,
    ncrit,
    transition_model,
    compressibility,
    max_viscous_iter,
    relaxation,
  }
  cond.validate()
  cond
}

///|
fn error_envelope(err : AirfoilError) -> String {
  let obj : Json = {
    "ok": false,
    "schema": "moonbit.airfoil.v1",
    "error": "\{@debug.Debug::to_repr(err)}",
  }
  obj.stringify()
}

///|
/// JSON boundary: list built-in benchmark airfoils.
pub fn benchmarks_json() -> String {
  let obj : Json = {
    "ok": true,
    "schema": "moonbit.airfoil.v1",
    "benchmarks": ToJson::to_json(benchmark_names()),
  }
  obj.stringify()
}

///|
/// JSON boundary: parse and validate an airfoil `.dat` text or benchmark name.
pub fn validate_dat_json(source_text : String) -> String {
  let payload : Json = try {
    let fields : Map[String, Json] = Map([])
    let (foil, kind) = resolve_airfoil(source_text, fields)
    let report = foil.validate()
    {
      "ok": true,
      "schema": "moonbit.airfoil.v1",
      "source_kind": ToJson::to_json(kind),
      "validation": ToJson::to_json(report),
    }
  } catch {
    err => return error_envelope(err)
  }
  payload.stringify()
}

///|
/// JSON boundary: run single-point aerodynamic analysis + 6-check physics audit.
pub fn analyze_json(source_text : String, options_json : String) -> String {
  let payload : Json = try {
    let fields = parse_options_map(options_json)
    let (foil, kind) = resolve_airfoil(source_text, fields)
    let cond = flow_from_options(fields)
    let res = analyze(foil, cond)
    let cert = audit_aero_result(foil, res)
    let wake_cd : Json = match (res.upper_bl, res.lower_bl) {
      (Some(u), Some(l)) => ToJson::to_json(integrate_wake_drag(u, l))
      _ => Json::null()
    }
    {
      "ok": true,
      "schema": "moonbit.airfoil.v1",
      "source_kind": ToJson::to_json(kind),
      "wake_cd": wake_cd,
      "result": ToJson::to_json(res),
      "audit": ToJson::to_json(cert),
    }
  } catch {
    err => return error_envelope(err)
  }
  payload.stringify()
}

///|
/// JSON boundary: run angle-of-attack polar sweep.
pub fn polar_json(source_text : String, options_json : String) -> String {
  let payload : Json = try {
    let fields = parse_options_map(options_json)
    let (foil, kind) = resolve_airfoil(source_text, fields)
    let cond = flow_from_options(fields)
    let a0 = opt_num(fields, "alpha_start_deg", -4.0)
    let a1 = opt_num(fields, "alpha_end_deg", 12.0)
    let step = opt_num(fields, "alpha_step_deg", 2.0)
    let polar = run_polar_sweep(foil, cond, a0, a1, step)
    {
      "ok": true,
      "schema": "moonbit.airfoil.v1",
      "source_kind": ToJson::to_json(kind),
      "polar": ToJson::to_json(polar),
    }
  } catch {
    err => return error_envelope(err)
  }
  payload.stringify()
}

///|
/// JSON boundary: inverse fixed-CL angle-of-attack solve + 6-check physics audit.
pub fn solve_cl_json(source_text : String, options_json : String) -> String {
  let payload : Json = try {
    let fields = parse_options_map(options_json)
    let (foil, kind) = resolve_airfoil(source_text, fields)
    let cond = flow_from_options(fields)
    let target_cl = opt_num(fields, "target_cl", 0.5)
    let res = solve_for_cl(foil, cond, target_cl)
    let cert = audit_aero_result(foil, res)
    {
      "ok": true,
      "schema": "moonbit.airfoil.v1",
      "source_kind": ToJson::to_json(kind),
      "result": ToJson::to_json(res),
      "audit": ToJson::to_json(cert),
    }
  } catch {
    err => return error_envelope(err)
  }
  payload.stringify()
}

///|
/// JSON boundary: compare baseline and candidate airfoils across an alpha sweep.
pub fn compare_json(
  baseline_source : String,
  candidate_source : String,
  options_json : String,
) -> String {
  let payload : Json = try {
    let fields = parse_options_map(options_json)
    let (base_foil, _) = resolve_airfoil(baseline_source, Map([]))
    let (cand_foil, _) = resolve_airfoil(candidate_source, fields)
    let cond = flow_from_options(fields)
    let a0 = opt_num(fields, "alpha_start_deg", -2.0)
    let a1 = opt_num(fields, "alpha_end_deg", 8.0)
    let step = opt_num(fields, "alpha_step_deg", 2.0)
    let tol_cl = opt_num(fields, "tol_cl", 0.02)
    let tol_cd = opt_num(fields, "tol_cd", 0.002)
    let tol_cm = opt_num(fields, "tol_cm", 0.01)
    let pb = run_polar_sweep(base_foil, cond, a0, a1, step)
    let pc = run_polar_sweep(cand_foil, cond, a0, a1, step)
    let diff = compare_polars(pb, pc, tol_cl~, tol_cd~, tol_cm~)
    {
      "ok": true,
      "schema": "moonbit.airfoil.v1",
      "diff": ToJson::to_json(diff),
    }
  } catch {
    err => return error_envelope(err)
  }
  payload.stringify()
}

///|
/// JSON boundary: render SVG surface Cp and geometry diagram.
pub fn svg_cp_json(source_text : String, options_json : String) -> String {
  let payload : Json = try {
    let fields = parse_options_map(options_json)
    let (foil, _) = resolve_airfoil(source_text, fields)
    let cond = flow_from_options(fields)
    let res = analyze(foil, cond)
    let svg = render_airfoil_cp_svg(foil, res)
    { "ok": true, "schema": "moonbit.airfoil.v1", "svg": ToJson::to_json(svg) }
  } catch {
    err => return error_envelope(err)
  }
  payload.stringify()
}

///|
/// JSON boundary: render SVG lift and drag polar charts.
pub fn svg_polar_json(source_text : String, options_json : String) -> String {
  let payload : Json = try {
    let fields = parse_options_map(options_json)
    let (foil, _) = resolve_airfoil(source_text, fields)
    let cond = flow_from_options(fields)
    let a0 = opt_num(fields, "alpha_start_deg", -4.0)
    let a1 = opt_num(fields, "alpha_end_deg", 12.0)
    let step = opt_num(fields, "alpha_step_deg", 2.0)
    let polar = run_polar_sweep(foil, cond, a0, a1, step)
    let svg = render_polar_svg(polar)
    { "ok": true, "schema": "moonbit.airfoil.v1", "svg": ToJson::to_json(svg) }
  } catch {
    err => return error_envelope(err)
  }
  payload.stringify()
}

///|
/// JSON boundary: render standalone offline HTML5 engineering dashboard.
pub fn html_report_json(source_text : String, options_json : String) -> String {
  let payload : Json = try {
    let fields = parse_options_map(options_json)
    let (foil, _) = resolve_airfoil(source_text, fields)
    let cond = flow_from_options(fields)
    let res = analyze(foil, cond)
    let cert = audit_aero_result(foil, res)
    let a0 = opt_num(fields, "alpha_start_deg", -4.0)
    let a1 = opt_num(fields, "alpha_end_deg", 12.0)
    let step = opt_num(fields, "alpha_step_deg", 2.0)
    let polar = run_polar_sweep(foil, cond, a0, a1, step)
    let html = render_html_report(foil, res, polar, cert)
    {
      "ok": true,
      "schema": "moonbit.airfoil.v1",
      "html": ToJson::to_json(html),
      "audit": ToJson::to_json(cert),
    }
  } catch {
    err => return error_envelope(err)
  }
  payload.stringify()
}

///|
/// JSON boundary: export XFOIL-compatible `.pol` text.
pub fn xfoil_polar_json(source_text : String, options_json : String) -> String {
  let payload : Json = try {
    let fields = parse_options_map(options_json)
    let (foil, _) = resolve_airfoil(source_text, fields)
    let cond = flow_from_options(fields)
    let a0 = opt_num(fields, "alpha_start_deg", -4.0)
    let a1 = opt_num(fields, "alpha_end_deg", 12.0)
    let step = opt_num(fields, "alpha_step_deg", 2.0)
    let polar = run_polar_sweep(foil, cond, a0, a1, step)
    {
      "ok": true,
      "schema": "moonbit.airfoil.v1",
      "polar_text": ToJson::to_json(polar.to_xfoil_polar()),
    }
  } catch {
    err => return error_envelope(err)
  }
  payload.stringify()
}

///|
fn resolve_multi_preset(
  preset : String,
  fields : Map[String, Json],
) -> Array[AirfoilElement] raise AirfoilError {
  let key = preset.trim().to_lower()
  match key {
    "slotted_flap" | "2elem" | "two_element" => {
      let flap_deg = opt_num(fields, "flap_deg", 22.0)
      let n_main = opt_int(fields, "n_main", 80)
      let n_flap = opt_int(fields, "n_flap", 48)
      multi_element_slotted_flap(flap_deflection_deg=flap_deg, n_main~, n_flap~)
    }
    "three_body" | "3elem" | "slat_main_flap" => {
      let slat_deg = opt_num(fields, "slat_deg", -22.0)
      let flap_deg = opt_num(fields, "flap_deg", 25.0)
      let n_main = opt_int(fields, "n_main", 72)
      let n_aux = opt_int(fields, "n_aux", 40)
      multi_element_three_body(
        slat_deflection_deg=slat_deg,
        flap_deflection_deg=flap_deg,
        n_main~,
        n_aux~,
      )
    }
    _ => raise InvalidParameter("unknown multi-element preset: " + preset)
  }
}

///|
/// JSON boundary: solve multi-element high-lift system (`slotted_flap` or `three_body`).
pub fn multi_element_json(preset : String, options_json : String) -> String {
  let payload : Json = try {
    let fields = parse_options_map(options_json)
    let elems = resolve_multi_preset(preset, fields)
    let cond = flow_from_options(fields)
    let res = analyze_multi_element(elems, cond)
    {
      "ok": true,
      "schema": "moonbit.airfoil.v1",
      "preset": ToJson::to_json(preset),
      "result": ToJson::to_json(res),
    }
  } catch {
    err => return error_envelope(err)
  }
  payload.stringify()
}

///|
/// JSON boundary: render SVG plot for a multi-element high-lift solve.
pub fn svg_multi_json(preset : String, options_json : String) -> String {
  let payload : Json = try {
    let fields = parse_options_map(options_json)
    let elems = resolve_multi_preset(preset, fields)
    let cond = flow_from_options(fields)
    let res = analyze_multi_element(elems, cond)
    let svg = render_multi_element_svg(res)
    { "ok": true, "schema": "moonbit.airfoil.v1", "svg": ToJson::to_json(svg) }
  } catch {
    err => return error_envelope(err)
  }
  payload.stringify()
}

///|
/// JSON boundary: exact method-of-images ground-effect analysis at `height_over_chord`.
pub fn ground_effect_json(
  source_text : String,
  options_json : String,
) -> String {
  let payload : Json = try {
    let fields = parse_options_map(options_json)
    let (foil, kind) = resolve_airfoil(source_text, fields)
    let cond = flow_from_options(fields)
    let h_c = opt_num(fields, "height_over_chord", 0.35)
    let res = analyze_ground_effect(foil, h_c, cond)
    {
      "ok": true,
      "schema": "moonbit.airfoil.v1",
      "source_kind": ToJson::to_json(kind),
      "result": ToJson::to_json(res),
    }
  } catch {
    err => return error_envelope(err)
  }
  payload.stringify()
}

///|
/// JSON boundary: fit Kulfan CST Bernstein parameterization to an airfoil.
pub fn cst_fit_json(source_text : String, options_json : String) -> String {
  let payload : Json = try {
    let fields = parse_options_map(options_json)
    let (foil, kind) = resolve_airfoil(source_text, fields)
    let order = opt_int(fields, "order", 6)
    let n1 = opt_num(fields, "n1", 0.5)
    let n2 = opt_num(fields, "n2", 1.0)
    let fit = fit_cst(foil, order~, n1~, n2~)
    {
      "ok": true,
      "schema": "moonbit.airfoil.v1",
      "source_kind": ToJson::to_json(kind),
      "fit": ToJson::to_json(fit),
    }
  } catch {
    err => return error_envelope(err)
  }
  payload.stringify()
}

///|
/// JSON boundary: constrained Levenberg-Marquardt DLS cruise L/D optimization.
pub fn optimize_ld_json(source_text : String, options_json : String) -> String {
  let payload : Json = try {
    let fields = parse_options_map(options_json)
    let (foil, kind) = resolve_airfoil(source_text, fields)
    let cond = flow_from_options(fields)
    let order = opt_int(fields, "order", 4)
    let min_t = opt_num(fields, "min_thickness", 0.10)
    let max_cm = opt_num(fields, "max_abs_cm", 0.15)
    let max_iter = opt_int(fields, "max_iter", 8)
    let n_panels = opt_int(fields, "n_panels", 64)
    let target_cl : Double? = match fields.get("target_cl") {
      Some(Number(v, ..)) => Some(v)
      _ => None
    }
    let cst0 = fit_cst(foil, order~).cst
    let opt = optimize_airfoil_ld(
      cst0,
      cond,
      min_thickness=min_t,
      max_abs_cm=max_cm,
      target_cl~,
      max_iter~,
      n_panels~,
    )
    {
      "ok": true,
      "schema": "moonbit.airfoil.v1",
      "source_kind": ToJson::to_json(kind),
      "optimization": ToJson::to_json(opt),
    }
  } catch {
    err => return error_envelope(err)
  }
  payload.stringify()
}

///|
/// JSON boundary: Levenberg-Marquardt DLS inverse-Cp airfoil designer driving a
/// starting airfoil's CST weights to match a target airfoil's surface Cp(x) profile.
pub fn inverse_cp_json(
  start_source : String,
  target_source : String,
  options_json : String,
) -> String {
  let payload : Json = try {
    let fields = parse_options_map(options_json)
    let (start_foil, _) = resolve_airfoil(start_source, Map([]))
    let (target_foil, _) = resolve_airfoil(target_source, Map([]))
    let cond = flow_from_options(fields)
    let order = opt_int(fields, "order", 4)
    let max_iter = opt_int(fields, "max_iter", 10)
    let n_panels = opt_int(fields, "n_panels", 64)
    let tol_rms = opt_num(fields, "tol_rms", 8.0e-3)
    let cst0 = fit_cst(start_foil, order~).cst
    let inv = optimize_inverse_cp(
      cst0,
      target_foil,
      cond,
      max_iter~,
      n_panels~,
      tol_rms~,
    )
    {
      "ok": true,
      "schema": "moonbit.airfoil.v1",
      "inverse_cp": ToJson::to_json(inv),
    }
  } catch {
    err => return error_envelope(err)
  }
  payload.stringify()
}

///|
/// JSON boundary: Glauert classical thin-airfoil theory analysis.
pub fn thin_airfoil_json(source_text : String, options_json : String) -> String {
  let payload : Json = try {
    let fields = parse_options_map(options_json)
    let (foil, kind) = resolve_airfoil(source_text, fields)
    let alpha_deg = opt_num(fields, "alpha_deg", 4.0)
    let n_quad = opt_int(fields, "n_quad", 240)
    let res = analyze_thin_airfoil(foil, alpha_deg, n_quad~)
    {
      "ok": true,
      "schema": "moonbit.airfoil.v1",
      "source_kind": ToJson::to_json(kind),
      "result": ToJson::to_json(res),
    }
  } catch {
    err => return error_envelope(err)
  }
  payload.stringify()
}

///|
fn wing_from_options(fields : Map[String, Json]) -> Wing3D raise AirfoilError {
  let planform = opt_str(fields, "planform", "tapered").to_lower()
  let span = opt_num(fields, "span", 10.0)
  let root_chord = opt_num(fields, "root_chord", 1.5)
  let tip_chord = opt_num(fields, "tip_chord", 0.75)
  let twist_deg = opt_num(fields, "twist_deg", 0.0)
  let name = opt_str(fields, "wing_name", "Wing3D")
  match planform {
    "tapered" | "rectangular" =>
      Wing3D::tapered(name, span, root_chord, tip_chord, twist_deg~)
    "elliptic" => Wing3D::elliptic(name, span, root_chord, twist_deg~)
    _ => raise InvalidParameter("unknown wing planform: " + planform)
  }
}

///|
/// JSON boundary: coupled 2D-to-3D Prandtl finite-wing lifting-line analysis.
pub fn wing3d_json(source_text : String, options_json : String) -> String {
  let payload : Json = try {
    let fields = parse_options_map(options_json)
    let (foil, kind) = resolve_airfoil(source_text, fields)
    let cond = flow_from_options(fields)
    let wing = wing_from_options(fields)
    let n_terms = opt_int(fields, "n_terms", 25)
    let res = solve_lifting_line(wing, foil, cond, n_terms~)
    {
      "ok": true,
      "schema": "moonbit.airfoil.v1",
      "source_kind": ToJson::to_json(kind),
      "result": ToJson::to_json(res),
    }
  } catch {
    err => return error_envelope(err)
  }
  payload.stringify()
}

///|
/// JSON boundary: render SVG spanwise loading chart for a 3D finite wing.
pub fn svg_wing_json(source_text : String, options_json : String) -> String {
  let payload : Json = try {
    let fields = parse_options_map(options_json)
    let (foil, _) = resolve_airfoil(source_text, fields)
    let cond = flow_from_options(fields)
    let wing = wing_from_options(fields)
    let n_terms = opt_int(fields, "n_terms", 25)
    let res = solve_lifting_line(wing, foil, cond, n_terms~)
    let svg = render_wing_loading_svg(res)
    { "ok": true, "schema": "moonbit.airfoil.v1", "svg": ToJson::to_json(svg) }
  } catch {
    err => return error_envelope(err)
  }
  payload.stringify()
}

///|
/// JSON boundary: OAT manufacturing/roughness RSS sensitivity + SplitMix64 Monte Carlo yield.
pub fn tolerance_json(source_text : String, options_json : String) -> String {
  let payload : Json = try {
    let fields = parse_options_map(options_json)
    let (foil, kind) = resolve_airfoil(source_text, fields)
    let cond = flow_from_options(fields)
    let budget : AeroToleranceBudget = {
      thickness_sigma_frac: opt_num(fields, "thickness_sigma", 0.02),
      camber_sigma_frac: opt_num(fields, "camber_sigma", 0.03),
      alpha_sigma_deg: opt_num(fields, "alpha_sigma", 0.25),
      ncrit_sigma: opt_num(fields, "ncrit_sigma", 1.5),
      roughness_trip_prob: opt_num(fields, "roughness_prob", 0.15),
      roughness_xtr: opt_num(fields, "roughness_xtr", 0.08),
    }
    let n_trials = opt_int(fields, "n_trials", 25)
    let seed_int = opt_int(fields, "seed", 1337)
    let seed = seed_int.to_uint64()
    let min_cl : Double? = match fields.get("min_cl") {
      Some(Number(v, ..)) => Some(v)
      _ => None
    }
    let max_cd : Double? = match fields.get("max_cd") {
      Some(Number(v, ..)) => Some(v)
      _ => None
    }
    let min_ld : Double? = match fields.get("min_ld") {
      Some(Number(v, ..)) => Some(v)
      _ => None
    }
    let sens = run_tolerance_sensitivity(foil, cond, budget~)
    let mc = run_monte_carlo_tolerance(
      foil,
      cond,
      budget~,
      n_trials~,
      seed~,
      min_cl_spec=min_cl,
      max_cd_spec=max_cd,
      min_ld_spec=min_ld,
    )
    {
      "ok": true,
      "schema": "moonbit.airfoil.v1",
      "source_kind": ToJson::to_json(kind),
      "sensitivity": ToJson::to_json(sens),
      "monte_carlo": ToJson::to_json(mc),
    }
  } catch {
    err => return error_envelope(err)
  }
  payload.stringify()
}

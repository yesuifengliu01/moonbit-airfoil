///|
#export_name("benchmarks_json")
pub fn benchmarks_json() -> String {
  @airfoil.benchmarks_json()
}

///|
#export_name("validate_dat_json")
pub fn validate_dat_json(source_text : String) -> String {
  @airfoil.validate_dat_json(source_text)
}

///|
#export_name("analyze_json")
pub fn analyze_json(source_text : String, options_json : String) -> String {
  @airfoil.analyze_json(source_text, options_json)
}

///|
#export_name("polar_json")
pub fn polar_json(source_text : String, options_json : String) -> String {
  @airfoil.polar_json(source_text, options_json)
}

///|
#export_name("solve_cl_json")
pub fn solve_cl_json(source_text : String, options_json : String) -> String {
  @airfoil.solve_cl_json(source_text, options_json)
}

///|
#export_name("compare_json")
pub fn compare_json(
  baseline_source : String,
  candidate_source : String,
  options_json : String,
) -> String {
  @airfoil.compare_json(baseline_source, candidate_source, options_json)
}

///|
#export_name("svg_cp_json")
pub fn svg_cp_json(source_text : String, options_json : String) -> String {
  @airfoil.svg_cp_json(source_text, options_json)
}

///|
#export_name("svg_polar_json")
pub fn svg_polar_json(source_text : String, options_json : String) -> String {
  @airfoil.svg_polar_json(source_text, options_json)
}

///|
#export_name("html_report_json")
pub fn html_report_json(source_text : String, options_json : String) -> String {
  @airfoil.html_report_json(source_text, options_json)
}

///|
#export_name("xfoil_polar_json")
pub fn xfoil_polar_json(source_text : String, options_json : String) -> String {
  @airfoil.xfoil_polar_json(source_text, options_json)
}

///|
#export_name("multi_element_json")
pub fn multi_element_json(preset : String, options_json : String) -> String {
  @airfoil.multi_element_json(preset, options_json)
}

///|
#export_name("svg_multi_json")
pub fn svg_multi_json(preset : String, options_json : String) -> String {
  @airfoil.svg_multi_json(preset, options_json)
}

///|
#export_name("ground_effect_json")
pub fn ground_effect_json(
  source_text : String,
  options_json : String,
) -> String {
  @airfoil.ground_effect_json(source_text, options_json)
}

///|
#export_name("cst_fit_json")
pub fn cst_fit_json(source_text : String, options_json : String) -> String {
  @airfoil.cst_fit_json(source_text, options_json)
}

///|
#export_name("optimize_ld_json")
pub fn optimize_ld_json(source_text : String, options_json : String) -> String {
  @airfoil.optimize_ld_json(source_text, options_json)
}

///|
#export_name("inverse_cp_json")
pub fn inverse_cp_json(
  start_source : String,
  target_source : String,
  options_json : String,
) -> String {
  @airfoil.inverse_cp_json(start_source, target_source, options_json)
}

///|
#export_name("thin_airfoil_json")
pub fn thin_airfoil_json(source_text : String, options_json : String) -> String {
  @airfoil.thin_airfoil_json(source_text, options_json)
}

///|
#export_name("wing3d_json")
pub fn wing3d_json(source_text : String, options_json : String) -> String {
  @airfoil.wing3d_json(source_text, options_json)
}

///|
#export_name("svg_wing_json")
pub fn svg_wing_json(source_text : String, options_json : String) -> String {
  @airfoil.svg_wing_json(source_text, options_json)
}

///|
#export_name("tolerance_json")
pub fn tolerance_json(source_text : String, options_json : String) -> String {
  @airfoil.tolerance_json(source_text, options_json)
}

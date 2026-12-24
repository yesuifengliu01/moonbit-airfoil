///|
test "JSON API endpoints cover benchmarks, validate, analyze, polar, cl, diff, svg, html, and errors" {
  let bm = @airfoil.benchmarks_json()
  assert_true(bm.contains("\"ok\":true"))
  assert_true(bm.contains("naca2412"))

  let val = @airfoil.validate_dat_json("naca2412")
  assert_true(val.contains("\"valid\":true"))

  let ana = @airfoil.analyze_json(
    "naca2412", "{\"alpha_deg\":4,\"reynolds\":1000000,\"viscous\":true,\"coupled\":true}",
  )
  assert_true(ana.contains("\"ok\":true"))
  assert_true(ana.contains("\"all_passed\":true"))

  let pol = @airfoil.polar_json(
    "naca0012", "{\"alpha_start_deg\":-2,\"alpha_end_deg\":4,\"alpha_step_deg\":2,\"reynolds\":2000000}",
  )
  assert_true(pol.contains("\"ok\":true"))
  assert_true(pol.contains("alpha_zero_lift_deg"))

  let cl_res = @airfoil.solve_cl_json(
    "naca2412", "{\"target_cl\":0.5,\"reynolds\":1000000}",
  )
  assert_true(cl_res.contains("\"ok\":true"))
  assert_true(cl_res.contains("\"all_passed\":true"))

  let diff_ok = @airfoil.compare_json(
    "naca2412", "naca2412", "{\"alpha_start_deg\":0,\"alpha_end_deg\":4,\"alpha_step_deg\":2}",
  )
  assert_true(diff_ok.contains("\"passed\":true"))

  let diff_fail = @airfoil.compare_json(
    "naca2412", "naca2412", "{\"flap_deg\":10,\"alpha_start_deg\":0,\"alpha_end_deg\":4,\"alpha_step_deg\":2,\"tol_cl\":0.05}",
  )
  assert_true(diff_fail.contains("\"passed\":false"))

  let svg1 = @airfoil.svg_cp_json("naca2412", "{\"alpha_deg\":4}")
  assert_true(svg1.contains("<svg "))
  let svg2 = @airfoil.svg_polar_json(
    "naca2412", "{\"alpha_start_deg\":0,\"alpha_end_deg\":4,\"alpha_step_deg\":2}",
  )
  assert_true(svg2.contains("<svg "))
  let html = @airfoil.html_report_json(
    "naca2412", "{\"alpha_deg\":4,\"alpha_start_deg\":0,\"alpha_end_deg\":4,\"alpha_step_deg\":2}",
  )
  assert_true(html.contains("<!DOCTYPE html>"))
  let xpol = @airfoil.xfoil_polar_json(
    "naca2412", "{\"alpha_start_deg\":0,\"alpha_end_deg\":4,\"alpha_step_deg\":2}",
  )
  assert_true(xpol.contains("Top_Xtr"))

  // Structured error envelopes
  let bad_opt = @airfoil.analyze_json("naca2412", "{broken")
  assert_true(bad_opt.contains("\"ok\":false"))
  let bad_mach = @airfoil.analyze_json("naca2412", "{\"mach\":0.99}")
  assert_true(bad_mach.contains("\"ok\":false"))
}

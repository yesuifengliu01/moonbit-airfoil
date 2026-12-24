///|
/// List the canonical names of all 15 built-in public aerodynamic benchmark airfoils.
pub fn benchmark_names() -> Array[String] {
  [
    "naca0009", "naca0012", "naca0015", "naca2412", "naca4412", "naca4415", "naca6409",
    "naca23012", "naca23015", "naca24112", "joukowsky_sym", "joukowsky_cam", "karman_trefftz",
    "naca2412_flap10", "cst_supercritical",
  ]
}

///|
/// Generate a built-in benchmark airfoil by canonical name (case-insensitive).
/// Also accepts arbitrary `"nacaXXXX"` (4-digit) or `"nacaXXXXX"` (5-digit) codes.
pub fn benchmark_airfoil(
  name : String,
  n_panels~ : Int32 = 140,
) -> Airfoil raise AirfoilError {
  let key = name.to_lower()
  match key {
    "naca0009" => Airfoil::naca4("0009", n_panels~)
    "naca0012" => Airfoil::naca4("0012", n_panels~)
    "naca0015" => Airfoil::naca4("0015", n_panels~)
    "naca2412" => Airfoil::naca4("2412", n_panels~)
    "naca4412" => Airfoil::naca4("4412", n_panels~)
    "naca4415" => Airfoil::naca4("4415", n_panels~)
    "naca6409" => Airfoil::naca4("6409", n_panels~)
    "naca23012" => Airfoil::naca5("23012", n_panels~)
    "naca23015" => Airfoil::naca5("23015", n_panels~)
    "naca24112" => Airfoil::naca5("24112", n_panels~)
    "joukowsky_sym" => Airfoil::joukowsky(-0.08, 0.0, n_panels~)
    "joukowsky_cam" => Airfoil::joukowsky(-0.08, 0.06, n_panels~)
    "karman_trefftz" =>
      Airfoil::karman_trefftz(-0.08, 0.05, te_angle_deg=12.0, n_panels~)
    "naca2412_flap10" => {
      let base = Airfoil::naca4("2412", n_panels~)
      base.deflect_flap(0.75, 10.0)
    }
    "cst_supercritical" =>
      CstAirfoil::supercritical_preset().to_airfoil(n_panels~)
    _ =>
      if key.has_prefix("naca") && key.length() == 8 {
        Airfoil::naca4(key[4:].to_owned(), n_panels~)
      } else if key.has_prefix("naca") && key.length() == 9 {
        Airfoil::naca5(key[4:].to_owned(), n_panels~)
      } else {
        raise InvalidParameter("unknown benchmark airfoil: " + name)
      }
  }
}

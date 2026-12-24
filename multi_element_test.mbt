///|
test "1-element MultiElementSolver reproduces single-element PanelSolver to machine precision" {
  let foil = @airfoil.Airfoil::naca4("2412", n_panels=80)
  let cond = @airfoil.FlowConditions::inviscid(5.0)
  let single = @airfoil.analyze(foil, cond)
  let multi = @airfoil.analyze_multi_element(
    [@airfoil.AirfoilElement::main(foil)],
    cond,
  )
  assert_eq(multi.elements.length(), 1)
  assert_true((multi.cl_total - single.cl).abs() < 1.0e-12)
  assert_true((multi.cm_total - single.cm_quarter_chord).abs() < 1.0e-12)
  assert_true(
    (multi.cl_circulation_total - single.cl_circulation).abs() < 1.0e-12,
  )
  assert_true(multi.streamfunction_residual < 1.0e-12)
  assert_true(multi.kutta_max_residual < 1.0e-12)
  let mut max_cp_diff = 0.0
  for i in 0..<single.nodes.length() {
    let d = (multi.elements[0].nodes[i].cp - single.nodes[i].cp).abs()
    if d > max_cp_diff {
      max_cp_diff = d
    }
  }
  assert_true(max_cp_diff < 1.0e-12)
}

///|
test "2-element slotted flap boosts lift, obeys global Kutta-Joukowski, and scales monotonically with flap angle" {
  let bare = @airfoil.Airfoil::naca4("2412", n_panels=80)
  let cond_inv = @airfoil.FlowConditions::inviscid(4.0)
  let bare_res = @airfoil.analyze(bare, cond_inv)

  let elems_10 = @airfoil.multi_element_slotted_flap(flap_deflection_deg=10.0)
  let elems_22 = @airfoil.multi_element_slotted_flap(flap_deflection_deg=22.0)
  let elems_30 = @airfoil.multi_element_slotted_flap(flap_deflection_deg=30.0)
  let r10 = @airfoil.analyze_multi_element(elems_10, cond_inv)
  let r22 = @airfoil.analyze_multi_element(elems_22, cond_inv)
  let r30 = @airfoil.analyze_multi_element(elems_30, cond_inv)

  // High-lift slotted flap strongly augments lift over bare wing and increases with deflection
  assert_true(r10.cl_total > bare_res.cl + 0.5)
  assert_true(r22.cl_total > r10.cl_total + 0.4)
  assert_true(r30.cl_total > r22.cl_total + 0.25)
  // Exact boundary streamfunction & Kutta conditions across both bodies
  assert_true(r22.streamfunction_residual < 1.0e-11)
  assert_true(r22.kutta_max_residual < 1.0e-11)
  // Global Kelvin / Kutta-Joukowski consistency across interacting bodies
  assert_true((r22.cl_total - r22.cl_circulation_total).abs() < 0.03)
  // Non-zero slot mass flux => distinct body streamfunctions
  let psi_diff = (r22.elements[0].streamfunction_value -
  r22.elements[1].streamfunction_value).abs()
  assert_true(psi_diff > 0.01)

  // Viscous mode computes positive Squire-Young drag on both elements and higher drag at larger flap deflection
  let cond_visc = @airfoil.FlowConditions::viscous(4.0, 2.0e6)
  let rv10 = @airfoil.analyze_multi_element(elems_10, cond_visc)
  let rv = @airfoil.analyze_multi_element(elems_22, cond_visc)
  assert_true(rv10.cd_total > 0.005 && rv10.cd_total < 0.08)
  assert_true(rv.cd_total > rv10.cd_total)
  assert_true(rv.elements[0].cd > 0.003)
  assert_true(rv.elements[1].cd > 0.001)
  assert_true(rv.lift_to_drag is Some(_))

  let svg = @airfoil.render_multi_element_svg(rv)
  assert_true(svg.contains("<svg"))
  assert_true(svg.contains("</svg>"))
  assert_true(svg.contains("SlottedFlap"))
}

///|
test "3-element slat + main + flap high-lift system solves cleanly and rejects intersecting geometry" {
  let elems3 = @airfoil.multi_element_three_body()
  let cond = @airfoil.FlowConditions::viscous(6.0, 3.0e6)
  let r3 = @airfoil.analyze_multi_element(elems3, cond)
  assert_eq(r3.elements.length(), 3)
  assert_true(r3.cl_total > 2.2)
  assert_true(r3.streamfunction_residual < 1.0e-11)
  assert_true(r3.kutta_max_residual < 1.0e-11)
  assert_true((r3.cl_total - r3.cl_circulation_total).abs() < 0.04)
  assert_true(r3.cd_total > 0.01)

  // Intersecting elements must raise GeometryError
  let main = @airfoil.Airfoil::naca4("2412", n_panels=50)
  let colliding = @airfoil.AirfoilElement::positioned(
    "Overlap", main, 0.4, 0.3, 0.0, 0.0,
  )
  let mut caught = false
  try {
    let _ = @airfoil.analyze_multi_element(
      [@airfoil.AirfoilElement::main(main), colliding],
      @airfoil.FlowConditions::inviscid(0.0),
    )
  } catch {
    @airfoil.GeometryError(_) => caught = true
    _ => ()
  }
  assert_true(caught)
}

///|
test "exact method-of-images ground effect satisfies ground streamline to 1e-12 and boosts lift near ground" {
  let foil = @airfoil.Airfoil::naca4("2412", n_panels=80)
  let cond = @airfoil.FlowConditions::inviscid(6.0)
  let g_close = @airfoil.analyze_ground_effect(foil, 0.25, cond)
  let g_mid = @airfoil.analyze_ground_effect(foil, 0.50, cond)
  let g_far = @airfoil.analyze_ground_effect(foil, 1.00, cond)
  let g_inf = @airfoil.analyze_ground_effect(foil, 500.0, cond)

  // Ground plane y = -h is an exact streamline to machine precision
  assert_true(g_close.ground_streamfunction_residual < 1.0e-12)
  assert_true(g_close.body_streamfunction_residual < 1.0e-12)
  assert_true(g_close.kutta_residual < 1.0e-12)
  assert_true(g_mid.ground_streamfunction_residual < 1.0e-12)

  // Asymptotic convergence to free-air solution as h/c -> infinity (O(1/h) in 2D)
  if (g_inf.cl - g_inf.cl_free_air).abs() >= 4.0e-4 {
    fail("g_inf.cl=\{g_inf.cl} vs free=\{g_inf.cl_free_air}")
  }
  assert_true((g_inf.cm_c4 - g_inf.cm_c4_free_air).abs() < 4.0e-4)

  // Classic 2D ground-effect physics (Tomotika 1933):
  // Near ground (small h/c), ram-cushion dominates and strongly boosts lift above free air.
  // At larger h/c (~1.0), the opposite-sign bound-vortex image reduces local inflow velocity
  // by ~Gamma/(4*pi*h), causing the classical 2D dip before approaching free air as h/c -> inf.
  assert_true(g_close.cl > g_mid.cl)
  assert_true(g_mid.cl > g_far.cl)
  assert_true(g_close.cl > g_close.cl_free_air)
  if g_close.cl_ratio <= 1.05 {
    fail(
      "g_close.cl=\{g_close.cl}, mid=\{g_mid.cl}, far=\{g_far.cl}, free=\{g_close.cl_free_air}, ratio=\{g_close.cl_ratio}",
    )
  }
  // Verify the classical 2D bound-vortex image dip around h/c = 1.0 at positive lift
  assert_true(g_far.cl < g_far.cl_free_air)

  // Open-TE airfoil also enforces exact ground streamline condition
  let open_foil = @airfoil.Airfoil::naca4("0012", n_panels=72, closed_te=false)
  let g_open = @airfoil.analyze_ground_effect(open_foil, 0.25, cond)
  assert_true(g_open.ground_streamfunction_residual < 1.0e-12)
  assert_true(g_open.cl > g_open.cl_free_air)

  // Ground penetration rejected cleanly
  let mut caught = false
  try {
    let _ = @airfoil.analyze_ground_effect(
      foil,
      0.10,
      @airfoil.FlowConditions::inviscid(12.0),
    )
  } catch {
    @airfoil.GeometryError(_) => caught = true
    _ => ()
  }
  assert_true(caught)
}

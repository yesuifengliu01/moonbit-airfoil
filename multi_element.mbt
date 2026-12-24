///|
/// Placement and geometry specification for one airfoil element inside a
/// multi-element high-lift assembly (e.g., leading-edge slat, main wing, slotted flap).
#derive(Debug, ToJson)
pub(all) struct AirfoilElement {
  name : String
  airfoil : Airfoil
  scale : Double
  dx : Double
  dy : Double
  deflection_deg : Double
  pivot_x : Double
  pivot_y : Double
}

///|
/// Construct a main/reference element at the origin with unit scale and zero deflection.
pub fn AirfoilElement::main(airfoil : Airfoil) -> AirfoilElement {
  {
    name: airfoil.name,
    airfoil,
    scale: 1.0,
    dx: 0.0,
    dy: 0.0,
    deflection_deg: 0.0,
    pivot_x: 0.0,
    pivot_y: 0.0,
  }
}

///|
/// Construct a positioned & deflected auxiliary element (slat or slotted flap).
pub fn AirfoilElement::positioned(
  name : String,
  airfoil : Airfoil,
  scale : Double,
  dx : Double,
  dy : Double,
  deflection_deg : Double,
  pivot_x~ : Double = 0.0,
  pivot_y~ : Double = 0.0,
) -> AirfoilElement {
  { name, airfoil, scale, dx, dy, deflection_deg, pivot_x, pivot_y, }
}

///|
/// Aerodynamic solution for a single element within a coupled multi-element solve.
#derive(Debug, ToJson)
pub(all) struct ElementAeroResult {
  name : String
  chord : Double
  nodes : Array[NodeAero]
  cl : Double
  cl_circulation : Double
  cd : Double
  cd_friction : Double
  cd_pressure : Double
  cd_inviscid_residual : Double
  cm_ref : Double
  cp_min : Double
  streamfunction_value : Double
  kutta_residual : Double
  upper_bl : SurfaceBoundaryLayer?
  lower_bl : SurfaceBoundaryLayer?
}

///|
/// Combined aerodynamic solution for a multi-element high-lift system.
#derive(Debug, ToJson)
pub(all) struct MultiElementResult {
  ref_chord : Double
  ref_x_moment : Double
  conditions : FlowConditions
  elements : Array[ElementAeroResult]
  cl_total : Double
  cl_circulation_total : Double
  cd_total : Double
  cd_friction_total : Double
  cd_pressure_total : Double
  cd_inviscid_residual_total : Double
  cm_total : Double
  lift_to_drag : Double?
  streamfunction_residual : Double
  kutta_max_residual : Double
}

///|
/// Result of an exact method-of-images ground-effect analysis at height `height_over_chord`.
#derive(Debug, ToJson)
pub(all) struct GroundEffectResult {
  airfoil_name : String
  height_over_chord : Double
  min_clearance_over_chord : Double
  ground_y : Double
  conditions : FlowConditions
  cl : Double
  cl_free_air : Double
  cl_ratio : Double
  cl_circulation : Double
  cd : Double
  cd_free_air : Double
  cm_c4 : Double
  cm_c4_free_air : Double
  cp_min : Double
  ground_streamfunction_residual : Double
  body_streamfunction_residual : Double
  kutta_residual : Double
  nodes : Array[NodeAero]
}

///|
/// Internal transformed geometry cache for one element in a multi-element solver.
priv struct ElementGeom {
  name : String
  pts : Array[Point2D]
  chord : Double
  n_nodes : Int32
  n_panels : Int32
  offset : Int32
  sharp_te : Bool
  s_coord : Array[Double]
  panel_len : Array[Double]
  panel_tx : Array[Double]
  panel_ty : Array[Double]
  te_gap : Double
  te_sx : Double
  te_sy : Double
  te_vort_factor : Double
  te_src_factor : Double
}

///|
/// Reusable pre-factored coupled linear-vorticity streamfunction panel solver
/// for `K >= 1` interacting airfoil elements (slat, main wing, single/multi-slotted flaps).
pub struct MultiElementSolver {
  ref_chord : Double
  ref_x_moment : Double
  priv elems : Array[ElementGeom]
  total_dim : Int32
  lu : LUFactor
  sol_0 : Array[Double]
  sol_90 : Array[Double]
}

///|
fn transform_element_points(
  elem : AirfoilElement,
) -> Array[Point2D] raise AirfoilError {
  if !is_finite(elem.scale) || elem.scale <= 1.0e-4 {
    raise InvalidParameter("element scale must be > 1e-4")
  }
  if !is_finite(elem.dx) ||
    !is_finite(elem.dy) ||
    !is_finite(elem.deflection_deg) ||
    !is_finite(elem.pivot_x) ||
    !is_finite(elem.pivot_y) {
    raise InvalidParameter("non-finite element transform parameter")
  }
  let report = elem.airfoil.validate()
  if !report.valid {
    let msg = if report.issues.is_empty() {
      "invalid element airfoil geometry"
    } else {
      report.issues[0].code + ": " + report.issues[0].message
    }
    raise GeometryError("element '" + elem.name + "': " + msg)
  }
  let d_rad = deg_to_rad(elem.deflection_deg)
  let cd = @math.cos(d_rad)
  let sd = @math.sin(d_rad)
  let out : Array[Point2D] = []
  for p in elem.airfoil.points {
    let ux = elem.scale * (p.x - elem.pivot_x)
    let uy = elem.scale * (p.y - elem.pivot_y)
    // Clockwise rotation by deflection_deg (>0 deflects trailing edge downward)
    let rx = ux * cd + uy * sd + elem.dx
    let ry = -ux * sd + uy * cd + elem.dy
    out.push({ x: rx, y: ry, })
  }
  out
}

///|
fn build_element_geom(
  elem : AirfoilElement,
  offset : Int32,
) -> ElementGeom raise AirfoilError {
  let pts = transform_element_points(elem)
  let m = pts.length()
  let n_panels = m - 1
  let s_coord = Array::make(m, 0.0)
  let panel_len = Array::make(n_panels, 0.0)
  let panel_tx = Array::make(n_panels, 0.0)
  let panel_ty = Array::make(n_panels, 0.0)
  for j in 0..<n_panels {
    let dx = pts[j + 1].x - pts[j].x
    let dy = pts[j + 1].y - pts[j].y
    let ds = hypot2(dx, dy)
    panel_len[j] = ds
    panel_tx[j] = dx / ds
    panel_ty[j] = dy / ds
    s_coord[j + 1] = s_coord[j] + ds
  }
  let te_dx = pts[0].x - pts[m - 1].x
  let te_dy = pts[0].y - pts[m - 1].y
  let te_gap = hypot2(te_dx, te_dy)
  let le = pts[leading_edge_index(pts)]
  let chord = hypot2(
    0.5 * (pts[0].x + pts[m - 1].x) - le.x,
    0.5 * (pts[0].y + pts[m - 1].y) - le.y,
  )
  let sharp_te = te_gap <= 1.0e-7 * chord
  let mut te_sx = 0.0
  let mut te_sy = 0.0
  let mut te_vort_factor = 0.0
  let mut te_src_factor = 0.0
  if !sharp_te {
    te_sx = te_dx / te_gap
    te_sy = te_dy / te_gap
    let u_dx = pts[0].x - pts[1].x
    let u_dy = pts[0].y - pts[1].y
    let u_len = hypot2(u_dx, u_dy)
    let l_dx = pts[m - 1].x - pts[m - 2].x
    let l_dy = pts[m - 1].y - pts[m - 2].y
    let l_len = hypot2(l_dx, l_dy)
    let bx = u_dx / u_len + l_dx / l_len
    let by = u_dy / u_len + l_dy / l_len
    let b_len = hypot2(bx, by)
    let t_bx = bx / b_len
    let t_by = by / b_len
    te_src_factor = 0.5 * (t_bx * te_sy - t_by * te_sx)
    te_vort_factor = -0.5 * (t_bx * te_sx + t_by * te_sy)
  }
  {
    name: elem.name,
    pts,
    chord,
    n_nodes: m,
    n_panels,
    offset,
    sharp_te,
    s_coord,
    panel_len,
    panel_tx,
    panel_ty,
    te_gap,
    te_sx,
    te_sy,
    te_vort_factor,
    te_src_factor,
  }
}

///|
/// Verify no pair of elements overlaps / intersects in global coordinates.
fn check_elements_disjoint(
  elems : Array[ElementGeom],
) -> Unit raise AirfoilError {
  let k_n = elems.length()
  for a in 0..<k_n {
    let pa = elems[a].pts
    for b in (a + 1)..<k_n {
      let pb = elems[b].pts
      // Fast AABB rejection
      let mut min_xa = pa[0].x
      let mut max_xa = pa[0].x
      let mut min_ya = pa[0].y
      let mut max_ya = pa[0].y
      for p in pa {
        if p.x < min_xa {
          min_xa = p.x
        }
        if p.x > max_xa {
          max_xa = p.x
        }
        if p.y < min_ya {
          min_ya = p.y
        }
        if p.y > max_ya {
          max_ya = p.y
        }
      }
      let mut min_xb = pb[0].x
      let mut max_xb = pb[0].x
      let mut min_yb = pb[0].y
      let mut max_yb = pb[0].y
      for p in pb {
        if p.x < min_xb {
          min_xb = p.x
        }
        if p.x > max_xb {
          max_xb = p.x
        }
        if p.y < min_yb {
          min_yb = p.y
        }
        if p.y > max_yb {
          max_yb = p.y
        }
      }
      if max_xa < min_xb - 1.0e-9 ||
        max_xb < min_xa - 1.0e-9 ||
        max_ya < min_yb - 1.0e-9 ||
        max_yb < min_ya - 1.0e-9 {
        continue
      }
      for i in 0..<(pa.length() - 1) {
        for j in 0..<(pb.length() - 1) {
          if segments_properly_intersect(pa[i], pa[i + 1], pb[j], pb[j + 1]) {
            raise GeometryError(
              "multi-element contours intersect between '" +
              elems[a].name +
              "' and '" +
              elems[b].name +
              "'",
            )
          }
        }
      }
      // Also reject one element strictly contained inside another (non-crossing overlap)
      fn point_in_poly(pt : Point2D, poly : Array[Point2D]) -> Bool {
        let mut inside = false
        let np = poly.length()
        for k in 0..<np {
          let p1 = poly[k]
          let p2 = poly[(k + 1) % np]
          if (p1.y > pt.y) != (p2.y > pt.y) {
            let x_int = p1.x + (pt.y - p1.y) * (p2.x - p1.x) / (p2.y - p1.y)
            if pt.x < x_int {
              inside = !inside
            }
          }
        }
        inside
      }
      if point_in_poly(pb[pb.length() / 2], pa) ||
        point_in_poly(pa[pa.length() / 2], pb) {
        raise GeometryError(
          "multi-element contour nested inside another between '" +
          elems[a].name +
          "' and '" +
          elems[b].name +
          "'",
        )
      }
    }
  }
}

///|
/// Build and factorize a coupled multi-element linear-vorticity streamfunction panel solver.
pub fn MultiElementSolver::build(
  elements : Array[AirfoilElement],
  ref_chord~ : Double = 1.0,
  ref_x_moment~ : Double = 0.25,
) -> MultiElementSolver raise AirfoilError {
  if elements.is_empty() {
    raise InvalidParameter("multi-element solver requires at least 1 element")
  }
  if !is_finite(ref_chord) || ref_chord <= 1.0e-6 {
    raise InvalidParameter("ref_chord must be > 1e-6")
  }
  if !is_finite(ref_x_moment) {
    raise InvalidParameter("ref_x_moment must be finite")
  }
  let elems : Array[ElementGeom] = []
  let mut offset = 0
  for e in elements {
    let eg = build_element_geom(e, offset)
    offset += eg.n_nodes + 1
    elems.push(eg)
  }
  check_elements_disjoint(elems)
  let dim = offset
  let mat = Array::make(dim * dim, 0.0)
  let rhs0 = Array::make(dim, 0.0)
  let rhs90 = Array::make(dim, 0.0)
  let n_elem = elems.length()

  for a in 0..<n_elem {
    let ea = elems[a]
    let eq_limit = if ea.sharp_te { ea.n_nodes - 1 } else { ea.n_nodes }
    for i in 0..<eq_limit {
      let row_idx = ea.offset + i
      let row = row_idx * dim
      let pi_pt = ea.pts[i]
      for b in 0..<n_elem {
        let eb = elems[b]
        for j in 0..<eb.n_panels {
          let (a_c, b_c) = panel_vortex_psi_coeffs(
            pi_pt,
            eb.pts[j],
            eb.panel_len[j],
            eb.panel_tx[j],
            eb.panel_ty[j],
          )
          mat[row + eb.offset + j] = mat[row + eb.offset + j] + a_c
          mat[row + eb.offset + j + 1] = mat[row + eb.offset + j + 1] + b_c
        }
        if !eb.sharp_te {
          let (ta, tb) = panel_vortex_psi_coeffs(
            pi_pt,
            eb.pts[eb.n_nodes - 1],
            eb.te_gap,
            eb.te_sx,
            eb.te_sy,
          )
          let t_vort = ta + tb
          let t_src = panel_source_psi_coeff(
            pi_pt,
            eb.pts[eb.n_nodes - 1],
            eb.te_gap,
            eb.te_sx,
            eb.te_sy,
          )
          let coeff = eb.te_vort_factor * t_vort + eb.te_src_factor * t_src
          mat[row + eb.offset + 0] = mat[row + eb.offset + 0] + coeff
          mat[row + eb.offset + eb.n_nodes - 1] = mat[row +
            eb.offset +
            eb.n_nodes -
            1] -
            coeff
        }
      }
      mat[row + ea.offset + ea.n_nodes] = -1.0
      rhs0[row_idx] = -pi_pt.y
      rhs90[row_idx] = pi_pt.x
    }
    if ea.sharp_te {
      let r = (ea.offset + ea.n_nodes - 1) * dim
      mat[r + ea.offset + 0] = 1.0
      mat[r + ea.offset + 1] = -2.0
      mat[r + ea.offset + 2] = 1.0
      mat[r + ea.offset + ea.n_nodes - 3] = -1.0
      mat[r + ea.offset + ea.n_nodes - 2] = 2.0
      mat[r + ea.offset + ea.n_nodes - 1] = -1.0
    }
    let rk = (ea.offset + ea.n_nodes) * dim
    mat[rk + ea.offset + 0] = 1.0
    mat[rk + ea.offset + ea.n_nodes - 1] = 1.0
  }

  let lu = LUFactor::factorize(mat, dim)
  let sol_0 = lu.solve(rhs0, refine_steps=2)
  let sol_90 = lu.solve(rhs90, refine_steps=2)
  { ref_chord, ref_x_moment, elems, total_dim: dim, lu, sol_0, sol_90, }
}

///|
/// Evaluate total streamfunction induced by all elements at target point `pt`.
fn MultiElementSolver::eval_psi(
  self : MultiElementSolver,
  pt : Point2D,
  sol : Array[Double],
  ca : Double,
  sa : Double,
) -> Double {
  let mut psi = ca * pt.y - sa * pt.x
  for eb in self.elems {
    let off = eb.offset
    for j in 0..<eb.n_panels {
      let (a_c, b_c) = panel_vortex_psi_coeffs(
        pt,
        eb.pts[j],
        eb.panel_len[j],
        eb.panel_tx[j],
        eb.panel_ty[j],
      )
      psi += a_c * sol[off + j] + b_c * sol[off + j + 1]
    }
    if !eb.sharp_te {
      let (ta, tb) = panel_vortex_psi_coeffs(
        pt,
        eb.pts[eb.n_nodes - 1],
        eb.te_gap,
        eb.te_sx,
        eb.te_sy,
      )
      let t_src = panel_source_psi_coeff(
        pt,
        eb.pts[eb.n_nodes - 1],
        eb.te_gap,
        eb.te_sx,
        eb.te_sy,
      )
      let coeff = eb.te_vort_factor * (ta + tb) + eb.te_src_factor * t_src
      psi += coeff * (sol[off + 0] - sol[off + eb.n_nodes - 1])
    }
  }
  psi
}

///|
/// Solve the coupled multi-element aerodynamic system at `conditions`.
/// Supports inviscid coupled potential flow and per-element viscous boundary-layer
/// drag decomposition (Thwaites + Drela e^N / Michel + Head + Squire-Young).
pub fn MultiElementSolver::solve(
  self : MultiElementSolver,
  conditions : FlowConditions,
) -> MultiElementResult raise AirfoilError {
  conditions.validate()
  let alpha_rad = deg_to_rad(conditions.alpha_deg)
  let ca = @math.cos(alpha_rad)
  let sa = @math.sin(alpha_rad)
  let sol = Array::makei(self.total_dim, i => {
    ca * self.sol_0[i] + sa * self.sol_90[i]
  })
  let comp = conditions.compressibility
  let mach = conditions.mach
  let elem_results : Array[ElementAeroResult] = []
  let mut cl_total = 0.0
  let mut cl_circ_total = 0.0
  let mut cd_total = 0.0
  let mut cd_f_total = 0.0
  let mut cd_p_total = 0.0
  let mut cd_inv_total = 0.0
  let mut cm_total = 0.0
  let mut max_psi_res = 0.0
  let mut max_kutta_res = 0.0

  for e in self.elems {
    let m = e.n_nodes
    let off = e.offset
    let psi_k = sol[off + m]
    let gamma = Array::makei(m, i => sol[off + i])
    let kutta_res = (gamma[0] + gamma[m - 1]).abs()
    if kutta_res > max_kutta_res {
      max_kutta_res = kutta_res
    }
    let eq_limit = if e.sharp_te { m - 1 } else { m }
    for i in 0..<eq_limit {
      let res_i = (self.eval_psi(e.pts[i], sol, ca, sa) - psi_k).abs()
      if res_i > max_psi_res {
        max_psi_res = res_i
      }
    }

    let nodes : Array[NodeAero] = []
    let mut cp_min = 1.0e30
    for i in 0..<m {
      let g = gamma[i]
      let cp0 = 1.0 - g * g
      let cp_c = apply_compressibility(cp0, mach, comp)
      if cp_c < cp_min {
        cp_min = cp_c
      }
      nodes.push({
        index: i,
        x: e.pts[i].x,
        y: e.pts[i].y,
        s: e.s_coord[i],
        gamma: g,
        ue: g.abs(),
        cp_incompressible: cp0,
        cp: cp_c,
      })
    }

    let mut fx = 0.0
    let mut fy = 0.0
    let mut cm_ref = 0.0
    let mut circ = 0.0
    for j in 0..<e.n_panels {
      let p1 = e.pts[j]
      let p2 = e.pts[j + 1]
      let dx = p2.x - p1.x
      let dy = p2.y - p1.y
      let xm = 0.5 * (p1.x + p2.x)
      let ym = 0.5 * (p1.y + p2.y)
      let cp_m = 0.5 * (nodes[j].cp + nodes[j + 1].cp)
      let dfx = -cp_m * dy
      let dfy = cp_m * dx
      fx += dfx
      fy += dfy
      cm_ref -= (xm - self.ref_x_moment) * dfy - ym * dfx
      circ += 0.5 * (gamma[j] + gamma[j + 1]) * e.panel_len[j]
    }
    if !e.sharp_te {
      let p1 = e.pts[m - 1]
      let p2 = e.pts[0]
      let dx = p2.x - p1.x
      let dy = p2.y - p1.y
      let xm = 0.5 * (p1.x + p2.x)
      let ym = 0.5 * (p1.y + p2.y)
      let cp_m = 0.5 * (nodes[m - 1].cp + nodes[0].cp)
      let dfx = -cp_m * dy
      let dfy = cp_m * dx
      fx += dfx
      fy += dfy
      cm_ref -= (xm - self.ref_x_moment) * dfy - ym * dfx
    }
    let cl_k = (-fx * sa + fy * ca) / self.ref_chord
    let cd_inv_k = (fx * ca + fy * sa) / self.ref_chord
    let cm_k = cm_ref / (self.ref_chord * self.ref_chord)
    let cl_circ_k = 2.0 * circ / self.ref_chord

    let mut cd_k = 0.0
    let mut cd_f_k = 0.0
    let mut cd_p_k = 0.0
    let mut ubl_opt : SurfaceBoundaryLayer? = None
    let mut lbl_opt : SurfaceBoundaryLayer? = None
    if conditions.viscous {
      // Transform element coordinates to local unit-chord frame [0, 1] for BL transition
      // and TE corner handling, scaling Reynolds number by element chord ratio.
      let chord_ratio = e.chord / self.ref_chord
      let re_elem = max_double(conditions.reynolds * chord_ratio, 1.0e4)
      let le_i = leading_edge_index(e.pts)
      let le_pt = e.pts[le_i]
      let te_mid : Point2D = {
        x: 0.5 * (e.pts[0].x + e.pts[m - 1].x),
        y: 0.5 * (e.pts[0].y + e.pts[m - 1].y),
      }
      let ch_tx = (te_mid.x - le_pt.x) / e.chord
      let ch_ty = (te_mid.y - le_pt.y) / e.chord
      let local_pts : Array[Point2D] = Array::makei(m, i => {
        let rx = e.pts[i].x - le_pt.x
        let ry = e.pts[i].y - le_pt.y
        {
          x: (rx * ch_tx + ry * ch_ty) / e.chord,
          y: (-rx * ch_ty + ry * ch_tx) / e.chord,
        }
      })
      let elem_pitch_deg = rad_to_deg(@math.atan2(-ch_ty, ch_tx))
      let alpha_elem = conditions.alpha_deg + elem_pitch_deg
      let (us, ux, uy, uu, _, ls, lx, ly, lu_arr, _) = build_surface_branches(
        local_pts, gamma,
      )
      let ubl = march_surface_boundary_layer(
        "upper",
        us,
        ux,
        uy,
        uu,
        re_elem,
        alpha_elem,
        conditions.xtr_upper,
        ncrit=conditions.ncrit,
        transition_model=conditions.transition_model,
      )
      let lbl = march_surface_boundary_layer(
        "lower",
        ls,
        lx,
        ly,
        lu_arr,
        re_elem,
        alpha_elem,
        conditions.xtr_lower,
        ncrit=conditions.ncrit,
        transition_model=conditions.transition_model,
      )
      cd_k = (ubl.cd_squire_young + lbl.cd_squire_young) * chord_ratio
      cd_f_k = (ubl.cd_friction + lbl.cd_friction) * chord_ratio
      cd_p_k = max_double(0.0, cd_k - cd_f_k)
      ubl_opt = Some(ubl)
      lbl_opt = Some(lbl)
    }

    cl_total += cl_k
    cl_circ_total += cl_circ_k
    cd_total += cd_k
    cd_f_total += cd_f_k
    cd_p_total += cd_p_k
    cd_inv_total += cd_inv_k
    cm_total += cm_k
    elem_results.push({
      name: e.name,
      chord: e.chord,
      nodes,
      cl: cl_k,
      cl_circulation: cl_circ_k,
      cd: cd_k,
      cd_friction: cd_f_k,
      cd_pressure: cd_p_k,
      cd_inviscid_residual: cd_inv_k,
      cm_ref: cm_k,
      cp_min,
      streamfunction_value: psi_k,
      kutta_residual: kutta_res,
      upper_bl: ubl_opt,
      lower_bl: lbl_opt,
    })
  }

  let ld = if conditions.viscous && cd_total > 1.0e-9 {
    Some(cl_total / cd_total)
  } else {
    None
  }
  {
    ref_chord: self.ref_chord,
    ref_x_moment: self.ref_x_moment,
    conditions,
    elements: elem_results,
    cl_total,
    cl_circulation_total: cl_circ_total,
    cd_total,
    cd_friction_total: cd_f_total,
    cd_pressure_total: cd_p_total,
    cd_inviscid_residual_total: cd_inv_total,
    cm_total,
    lift_to_drag: ld,
    streamfunction_residual: max_psi_res,
    kutta_max_residual: max_kutta_res,
  }
}

///|
/// Convenience single-call multi-element aerodynamic solve.
pub fn analyze_multi_element(
  elements : Array[AirfoilElement],
  conditions : FlowConditions,
  ref_chord~ : Double = 1.0,
  ref_x_moment~ : Double = 0.25,
) -> MultiElementResult raise AirfoilError {
  let solver = MultiElementSolver::build(elements, ref_chord~, ref_x_moment~)
  solver.solve(conditions)
}

///|
/// Built-in 2-element high-lift benchmark: NACA 2412 main wing + 28%-chord NACA 0012
/// slotted Fowler flap positioned with realistic gap and overlap.
pub fn multi_element_slotted_flap(
  flap_deflection_deg~ : Double = 22.0,
  n_main~ : Int32 = 80,
  n_flap~ : Int32 = 48,
) -> Array[AirfoilElement] raise AirfoilError {
  let main = Airfoil::naca4("2412", n_panels=n_main)
  let flap = Airfoil::naca4("0012", n_panels=n_flap)
  [
    AirfoilElement::main(main),
    AirfoilElement::positioned(
      "SlottedFlap(0012)", flap, 0.28, 0.96, -0.055, flap_deflection_deg,
    ),
  ]
}

///|
/// Built-in 3-element high-lift benchmark: leading-edge slat + NACA 2412 main element
/// + slotted trailing-edge flap.
pub fn multi_element_three_body(
  slat_deflection_deg~ : Double = -22.0,
  flap_deflection_deg~ : Double = 25.0,
  n_main~ : Int32 = 72,
  n_aux~ : Int32 = 40,
) -> Array[AirfoilElement] raise AirfoilError {
  let slat = Airfoil::naca4("4412", n_panels=n_aux)
  let main = Airfoil::naca4("2412", n_panels=n_main)
  let flap = Airfoil::naca4("0012", n_panels=n_aux)
  [
    AirfoilElement::positioned(
      "LeadingSlat(4412)", slat, 0.16, -0.17, -0.025, slat_deflection_deg,
    ),
    AirfoilElement::main(main),
    AirfoilElement::positioned(
      "SlottedFlap(0012)", flap, 0.28, 0.96, -0.060, flap_deflection_deg,
    ),
  ]
}

///|
/// Exact Method-of-Images Ground-Effect aerodynamic solver.
///
/// Places the airfoil pitched at `conditions.alpha_deg` (about quarter-chord `x = 0.25`)
/// in a horizontal freestream `V_inf = (1, 0)` parallel to an impermeable ground plane
/// at `y = -height_over_chord`. Mirrors every vortex panel with opposite circulation
/// `(-gamma)` and blunt-TE closure sources with equal sign across `y = ground_y`,
/// enforcing exact zero normal velocity `v_y(x, ground_y) = 0` (`psi = ground_y`) to
/// machine precision (`< 1e-12`).
pub fn analyze_ground_effect(
  airfoil : Airfoil,
  height_over_chord : Double,
  conditions : FlowConditions,
) -> GroundEffectResult raise AirfoilError {
  conditions.validate()
  if !is_finite(height_over_chord) || height_over_chord <= 0.05 {
    raise InvalidParameter("height_over_chord must be > 0.05")
  }
  let report = airfoil.validate()
  if !report.valid {
    raise GeometryError("invalid airfoil geometry for ground-effect analysis")
  }
  // Free-air reference solve at identical flow conditions
  let free_air = analyze(airfoil, conditions)

  // Pitch airfoil nose-up by alpha_deg around (0.25, 0) into wind-aligned frame
  // where the ground plane is horizontal at y = -height_over_chord.
  let alpha_rad = deg_to_rad(conditions.alpha_deg)
  let ca = @math.cos(alpha_rad)
  let sa = @math.sin(alpha_rad)
  let ground_y = -height_over_chord
  let m = airfoil.points.length()
  let n_panels = m - 1
  let pts : Array[Point2D] = []
  let mut min_y = 1.0e30
  for p in airfoil.points {
    let rx = p.x - 0.25
    let ry = p.y
    let wx = 0.25 + rx * ca + ry * sa
    let wy = -rx * sa + ry * ca
    if wy < min_y {
      min_y = wy
    }
    pts.push({ x: wx, y: wy, })
  }
  let min_clearance = min_y - ground_y
  if min_clearance <= 0.01 {
    raise GeometryError(
      "airfoil penetrates or is within 0.01c of ground plane (clearance = " +
      min_clearance.to_string() +
      ")",
    )
  }

  let s_coord = Array::make(m, 0.0)
  let panel_len = Array::make(n_panels, 0.0)
  let panel_tx = Array::make(n_panels, 0.0)
  let panel_ty = Array::make(n_panels, 0.0)
  for j in 0..<n_panels {
    let dx = pts[j + 1].x - pts[j].x
    let dy = pts[j + 1].y - pts[j].y
    let ds = hypot2(dx, dy)
    panel_len[j] = ds
    panel_tx[j] = dx / ds
    panel_ty[j] = dy / ds
    s_coord[j + 1] = s_coord[j] + ds
  }
  let te_dx = pts[0].x - pts[m - 1].x
  let te_dy = pts[0].y - pts[m - 1].y
  let te_gap = hypot2(te_dx, te_dy)
  let le = pts[leading_edge_index(pts)]
  let chord = hypot2(
    0.5 * (pts[0].x + pts[m - 1].x) - le.x,
    0.5 * (pts[0].y + pts[m - 1].y) - le.y,
  )
  let sharp_te = te_gap <= 1.0e-7 * chord
  let mut te_sx = 0.0
  let mut te_sy = 0.0
  let mut te_vort_factor = 0.0
  let mut te_src_factor = 0.0
  if !sharp_te {
    te_sx = te_dx / te_gap
    te_sy = te_dy / te_gap
    let u_dx = pts[0].x - pts[1].x
    let u_dy = pts[0].y - pts[1].y
    let u_len = hypot2(u_dx, u_dy)
    let l_dx = pts[m - 1].x - pts[m - 2].x
    let l_dy = pts[m - 1].y - pts[m - 2].y
    let l_len = hypot2(l_dx, l_dy)
    let bx = u_dx / u_len + l_dx / l_len
    let by = u_dy / u_len + l_dy / l_len
    let b_len = hypot2(bx, by)
    let t_bx = bx / b_len
    let t_by = by / b_len
    te_src_factor = 0.5 * (t_bx * te_sy - t_by * te_sx)
    te_vort_factor = -0.5 * (t_bx * te_sx + t_by * te_sy)
  }

  // Image points reflected across y = ground_y
  let img_pts : Array[Point2D] = Array::makei(m, i => {
    x: pts[i].x,
    y: 2.0 * ground_y - pts[i].y,
  })

  let dim = m + 1
  let mat = Array::make(dim * dim, 0.0)
  let rhs = Array::make(dim, 0.0)
  let eq_limit = if sharp_te { m - 1 } else { m }

  for i in 0..<eq_limit {
    let row = i * dim
    let pi_pt = pts[i]
    for j in 0..<n_panels {
      // Real panel (+gamma)
      let (a_r, b_r) = panel_vortex_psi_coeffs(
        pi_pt,
        pts[j],
        panel_len[j],
        panel_tx[j],
        panel_ty[j],
      )
      // Reflected image panel (-gamma)
      let (a_i, b_i) = panel_vortex_psi_coeffs(
        pi_pt,
        img_pts[j],
        panel_len[j],
        panel_tx[j],
        -panel_ty[j],
      )
      mat[row + j] = mat[row + j] + (a_r - a_i)
      mat[row + j + 1] = mat[row + j + 1] + (b_r - b_i)
    }
    if !sharp_te {
      let (ta_r, tb_r) = panel_vortex_psi_coeffs(
        pi_pt,
        pts[m - 1],
        te_gap,
        te_sx,
        te_sy,
      )
      let (ta_i, tb_i) = panel_vortex_psi_coeffs(
        pi_pt,
        img_pts[m - 1],
        te_gap,
        te_sx,
        -te_sy,
      )
      let ts_r = panel_source_psi_coeff(pi_pt, pts[m - 1], te_gap, te_sx, te_sy)
      let ts_i = panel_source_psi_coeff(
        pi_pt,
        img_pts[m - 1],
        te_gap,
        te_sx,
        -te_sy,
      )
      let coeff = te_vort_factor * (ta_r + tb_r - (ta_i + tb_i)) +
        te_src_factor * (ts_r + ts_i)
      mat[row + 0] = mat[row + 0] + coeff
      mat[row + m - 1] = mat[row + m - 1] - coeff
    }
    mat[row + m] = -1.0
    // Horizontal freestream psi_inf = y
    rhs[i] = -pi_pt.y
  }
  if sharp_te {
    let r = (m - 1) * dim
    mat[r + 0] = 1.0
    mat[r + 1] = -2.0
    mat[r + 2] = 1.0
    mat[r + m - 3] = -1.0
    mat[r + m - 2] = 2.0
    mat[r + m - 1] = -1.0
  }
  let rk = m * dim
  mat[rk + 0] = 1.0
  mat[rk + m - 1] = 1.0

  let lu = LUFactor::factorize(mat, dim)
  let sol = lu.solve(rhs, refine_steps=2)
  let gamma = Array::makei(m, i => sol[i])
  let psi_body = sol[m]

  fn eval_ge_psi(pt : Point2D) -> Double {
    let mut psi = pt.y
    for j in 0..<n_panels {
      let (a_r, b_r) = panel_vortex_psi_coeffs(
        pt,
        pts[j],
        panel_len[j],
        panel_tx[j],
        panel_ty[j],
      )
      let (a_i, b_i) = panel_vortex_psi_coeffs(
        pt,
        img_pts[j],
        panel_len[j],
        panel_tx[j],
        -panel_ty[j],
      )
      psi += (a_r - a_i) * gamma[j] + (b_r - b_i) * gamma[j + 1]
    }
    if !sharp_te {
      let (ta_r, tb_r) = panel_vortex_psi_coeffs(
        pt,
        pts[m - 1],
        te_gap,
        te_sx,
        te_sy,
      )
      let (ta_i, tb_i) = panel_vortex_psi_coeffs(
        pt,
        img_pts[m - 1],
        te_gap,
        te_sx,
        -te_sy,
      )
      let ts_r = panel_source_psi_coeff(pt, pts[m - 1], te_gap, te_sx, te_sy)
      let ts_i = panel_source_psi_coeff(
        pt,
        img_pts[m - 1],
        te_gap,
        te_sx,
        -te_sy,
      )
      let coeff = te_vort_factor * (ta_r + tb_r - (ta_i + tb_i)) +
        te_src_factor * (ts_r + ts_i)
      psi += coeff * (gamma[0] - gamma[m - 1])
    }
    psi
  }

  let mut body_res = 0.0
  for i in 0..<eq_limit {
    let e_i = (eval_ge_psi(pts[i]) - psi_body).abs()
    if e_i > body_res {
      body_res = e_i
    }
  }
  // Independently check ground streamline condition psi(x, ground_y) == ground_y
  // across 41 sample stations spanning [-0.5, 1.5]
  let mut ground_res = 0.0
  for k in 0..<=40 {
    let x_g = -0.5 + 2.0 * k.to_double() / 40.0
    let e_g = (eval_ge_psi({ x: x_g, y: ground_y, }) - ground_y).abs()
    if e_g > ground_res {
      ground_res = e_g
    }
  }
  let kutta_res = (gamma[0] + gamma[m - 1]).abs()

  let nodes : Array[NodeAero] = []
  let mut cp_min = 1.0e30
  for i in 0..<m {
    let g = gamma[i]
    let cp0 = 1.0 - g * g
    let cp_c = apply_compressibility(
      cp0,
      conditions.mach,
      conditions.compressibility,
    )
    if cp_c < cp_min {
      cp_min = cp_c
    }
    nodes.push({
      index: i,
      x: airfoil.points[i].x,
      y: airfoil.points[i].y,
      s: s_coord[i],
      gamma: g,
      ue: g.abs(),
      cp_incompressible: cp0,
      cp: cp_c,
    })
  }

  // Wind-axis pressure force integration (freestream is strictly horizontal (1, 0)):
  // Lift = +Fy, Drag = +Fx, Moment about (0.25, 0) nose-up CW = -((xm-0.25)*dFy - ym*dFx).
  let mut fx = 0.0
  let mut fy = 0.0
  let mut cm_q = 0.0
  let mut circ = 0.0
  for j in 0..<n_panels {
    let p1 = pts[j]
    let p2 = pts[j + 1]
    let dx = p2.x - p1.x
    let dy = p2.y - p1.y
    let xm = 0.5 * (p1.x + p2.x)
    let ym = 0.5 * (p1.y + p2.y)
    let cp_m = 0.5 * (nodes[j].cp + nodes[j + 1].cp)
    let dfx = -cp_m * dy
    let dfy = cp_m * dx
    fx += dfx
    fy += dfy
    cm_q -= (xm - 0.25) * dfy - ym * dfx
    circ += 0.5 * (gamma[j] + gamma[j + 1]) * panel_len[j]
  }
  if !sharp_te {
    let p1 = pts[m - 1]
    let p2 = pts[0]
    let dx = p2.x - p1.x
    let dy = p2.y - p1.y
    let xm = 0.5 * (p1.x + p2.x)
    let ym = 0.5 * (p1.y + p2.y)
    let cp_m = 0.5 * (nodes[m - 1].cp + nodes[0].cp)
    let dfx = -cp_m * dy
    let dfy = cp_m * dx
    fx += dfx
    fy += dfy
    cm_q -= (xm - 0.25) * dfy - ym * dfx
  }
  let _ = fx
  let cl = fy / chord
  let cm_c4 = cm_q / (chord * chord)
  let cl_circ = 2.0 * circ / chord

  let mut cd = 0.0
  if conditions.viscous {
    let (us, ux, uy, uu, _, ls, lx, ly, lu_arr, _) = build_surface_branches(
      airfoil.points,
      gamma,
    )
    let ubl = march_surface_boundary_layer(
      "upper",
      us,
      ux,
      uy,
      uu,
      conditions.reynolds,
      conditions.alpha_deg,
      conditions.xtr_upper,
      ncrit=conditions.ncrit,
      transition_model=conditions.transition_model,
    )
    let lbl = march_surface_boundary_layer(
      "lower",
      ls,
      lx,
      ly,
      lu_arr,
      conditions.reynolds,
      conditions.alpha_deg,
      conditions.xtr_lower,
      ncrit=conditions.ncrit,
      transition_model=conditions.transition_model,
    )
    cd = ubl.cd_squire_young + lbl.cd_squire_young
  }
  let cl_ratio = if free_air.cl.abs() > 1.0e-6 { cl / free_air.cl } else { 1.0 }
  {
    airfoil_name: airfoil.name,
    height_over_chord,
    min_clearance_over_chord: min_clearance,
    ground_y,
    conditions,
    cl,
    cl_free_air: free_air.cl,
    cl_ratio,
    cl_circulation: cl_circ,
    cd,
    cd_free_air: free_air.cd,
    cm_c4,
    cm_c4_free_air: free_air.cm_quarter_chord,
    cp_min,
    ground_streamfunction_residual: ground_res,
    body_streamfunction_residual: body_res,
    kutta_residual: kutta_res,
    nodes,
  }
}

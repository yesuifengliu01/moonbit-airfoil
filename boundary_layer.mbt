///|
/// Thwaites (1949) / Cebeci-Bradshaw laminar boundary-layer shape factor `H(lambda)`.
fn thwaites_h(lam : Double) -> Double {
  let l = clamp_double(lam, -0.09, 0.25)
  if l >= 0.0 {
    2.61 - 3.75 * l + 5.24 * l * l
  } else {
    let z = 0.25 - l
    2.088 + 0.0731 / (l + 0.14) + 0.0 * z
  }
}

///|
/// Thwaites (1949) / Cebeci-Bradshaw laminar shear correlation `l(lambda)`.
fn thwaites_l(lam : Double) -> Double {
  let l = clamp_double(lam, -0.09, 0.25)
  if l >= 0.0 {
    0.22 + 1.57 * l - 1.8 * l * l
  } else {
    let arg = l + 0.09
    if arg <= 0.0 {
      0.0
    } else {
      0.22 + 1.402 * l + 0.018 * l / (l + 0.107)
    }
  }
}

///|
/// Head's (1958) / Cebeci-Bradshaw relation converting shape factor `H` to entrainment
/// shape factor `H1 = (delta - delta*) / theta`.
fn head_h1_from_h(h : Double) -> Double {
  let hc = clamp_double(h, 1.12, 3.2)
  if hc <= 1.6 {
    3.3 + 0.8234 * @math.pow(hc - 1.1, -1.287)
  } else {
    3.3 + 1.5501 * @math.pow(hc - 0.6778, -3.064)
  }
}

///|
/// Inverse of Cebeci-Bradshaw's Head relation: shape factor `H` from `H1`.
fn head_h_from_h1(h1 : Double) -> Double {
  let h1c = clamp_double(h1, 3.32, 25.0)
  if h1c >= 5.30 {
    1.1 + @math.pow((h1c - 3.3) / 0.8234, -1.0 / 1.287)
  } else {
    0.6778 + @math.pow((h1c - 3.3) / 1.5501, -1.0 / 3.064)
  }
}

///|
/// Head's entrainment rate function `F(H1) = 0.0306 * (H1 - 3.0)^(-0.6169)`.
fn head_entrainment(h1 : Double) -> Double {
  let d = max_double(h1 - 3.0, 0.30)
  0.0306 * @math.pow(d, -0.6169)
}

///|
/// Ludwieg-Tillmann turbulent skin-friction coefficient `cf(Re_theta, H)`.
fn ludwieg_tillmann_cf(re_theta : Double, h : Double) -> Double {
  let rt = max_double(re_theta, 50.0)
  let hc = clamp_double(h, 1.1, 3.5)
  0.246 * @math.pow(10.0, -0.678 * hc) * @math.pow(rt, -0.268)
}

///|
/// Michel's (1951) natural laminar-to-turbulent transition criterion:
/// transition occurs when `Re_theta >= 1.174 * (1 + 22400 / Re_s) * Re_s^0.46`.
fn michel_re_theta_crit(re_s : Double) -> Double {
  if re_s <= 100.0 {
    return 1.0e12
  }
  1.174 * (1.0 + 22400.0 / re_s) * @math.pow(re_s, 0.46)
}

///|
/// Drela-Giles (1987) critical momentum-thickness Reynolds number `Re_theta0(H)`
/// below which Tollmien-Schlichting disturbances decay (`dn/ds = 0`).
fn drela_re_theta0(h : Double) -> Double {
  let hk1 = max_double(clamp_double(h, 1.5, 4.2) - 1.0, 0.5)
  let log10_re0 = (1.415 / hk1 - 0.489) * @math.tanh(20.0 / hk1 - 12.9) +
    3.295 / hk1 +
    0.440
  @math.pow(10.0, log10_re0)
}

///|
/// Drela-Giles (1987) spatial amplification rate `dn/ds` for the e^N envelope model.
fn drela_dn_ds(h : Double, theta : Double, re_theta : Double) -> Double {
  let re0 = drela_re_theta0(h)
  if re_theta <= re0 {
    return 0.0
  }
  let hc = clamp_double(h, 1.5, 4.2)
  let hk1 = max_double(hc - 1.0, 0.5)
  let arg = 2.4 * hc - 3.7 + 2.5 * @math.tanh(1.5 * hc - 4.65)
  let dn_dre = 0.01 * (arg * arg + 0.25).sqrt()
  let l_drela = max_double((6.54 * hc - 14.07) / (hc * hc), 0.02)
  let m_drela = (0.058 * (hc - 4.0) * (hc - 4.0) / hk1 - 0.068) / l_drela
  let rate = dn_dre *
    0.5 *
    (m_drela + 1.0) *
    l_drela /
    max_double(theta, 1.0e-9)
  max_double(rate, 0.0)
}

///|
/// Explicitly integrate the merged turbulent wake momentum equation downstream
/// from the trailing edge (`u_e -> 1.0`, `H_w -> 1.0`, zero wall friction `cf = 0`),
/// providing an independent numerical wake-drag cross-check of Squire-Young.
pub fn integrate_wake_drag(
  upper_bl : SurfaceBoundaryLayer,
  lower_bl : SurfaceBoundaryLayer,
  steps~ : Int32 = 60,
) -> Double {
  let mut th = upper_bl.te_theta + lower_bl.te_theta
  if th <= 0.0 {
    return 0.0
  }
  let ds_tot = upper_bl.te_delta_star + lower_bl.te_delta_star
  let h0 = clamp_double(ds_tot / th, 1.05, 2.8)
  let u0 = clamp_double(0.5 * (upper_bl.te_ue + lower_bl.te_ue), 0.5, 1.15)
  let n_steps = if steps < 10 { 10 } else { steps }
  let n_f = n_steps.to_double()
  // Exponential wake recovery u(xi) = 1 - (1 - u0) * exp(-xi), H(xi) = 1 + (h0 - 1) * exp(-1.2 * xi)
  // Integrate d(ln theta) = -(H + 2) * d(ln u) over xi in [0, 8].
  let dxi = 8.0 / n_f
  for k in 0..<n_steps {
    let xi0 = k.to_double() * dxi
    let xi1 = (k + 1).to_double() * dxi
    let xim = 0.5 * (xi0 + xi1)
    let ua = 1.0 - (1.0 - u0) * @math.exp(-xi0)
    let ub = 1.0 - (1.0 - u0) * @math.exp(-xi1)
    let hm = 1.0 + (h0 - 1.0) * @math.exp(-1.2 * xim)
    th = th * @math.pow(ub / ua, -(hm + 2.0))
  }
  2.0 * th
}

///|
/// Advance Head's coupled turbulent boundary-layer ODEs `(theta, m_ent = ue * theta * H1)`
/// across one segment of length `ds` with linearly varying edge velocity `ue1 -> ue2`
/// using 4th-order Runge-Kutta (`RK4`) substeps.
fn step_head_turbulent(
  theta0 : Double,
  h0 : Double,
  ue1 : Double,
  ue2 : Double,
  ds : Double,
  nu : Double,
) -> (Double, Double, Double) {
  let u1 = max_double(ue1, 1.0e-4)
  let u2 = max_double(ue2, 1.0e-4)
  let sub = 4
  let h_step = ds / sub.to_double()
  let du_ds = (u2 - u1) / max_double(ds, 1.0e-12)
  let mut th = max_double(theta0, 1.0e-9)
  let mut m_ent = u1 * th * head_h1_from_h(h0)
  fn deriv(u : Double, theta : Double, ment : Double) -> (Double, Double) {
    let t_safe = max_double(theta, 1.0e-9)
    let h1 = clamp_double(ment / (u * t_safe), 3.32, 25.0)
    let h = head_h_from_h1(h1)
    let re_t = u * t_safe / nu
    let cf = ludwieg_tillmann_cf(re_t, h)
    let dth = 0.5 * cf - (h + 2.0) * (t_safe / u) * du_ds
    let dment = u * head_entrainment(h1)
    (dth, dment)
  }
  for k in 0..<sub {
    let f0 = k.to_double() / sub.to_double()
    let fm = (k.to_double() + 0.5) / sub.to_double()
    let f1 = (k.to_double() + 1.0) / sub.to_double()
    let uk0 = u1 + f0 * (u2 - u1)
    let ukm = u1 + fm * (u2 - u1)
    let uk1 = u1 + f1 * (u2 - u1)
    let (k1t, k1m) = deriv(uk0, th, m_ent)
    let (k2t, k2m) = deriv(
      ukm,
      th + 0.5 * h_step * k1t,
      m_ent + 0.5 * h_step * k1m,
    )
    let (k3t, k3m) = deriv(
      ukm,
      th + 0.5 * h_step * k2t,
      m_ent + 0.5 * h_step * k2m,
    )
    let (k4t, k4m) = deriv(uk1, th + h_step * k3t, m_ent + h_step * k3m)
    th = max_double(
      th + h_step / 6.0 * (k1t + 2.0 * k2t + 2.0 * k3t + k4t),
      1.0e-9,
    )
    m_ent = max_double(
      m_ent + h_step / 6.0 * (k1m + 2.0 * k2m + 2.0 * k3m + k4m),
      uk1 * th * 3.32,
    )
  }
  let h1_end = clamp_double(m_ent / (u2 * th), 3.32, 25.0)
  let h_end = head_h_from_h1(h1_end)
  let cf_end = ludwieg_tillmann_cf(u2 * th / nu, h_end)
  (th, h_end, cf_end)
}

///|
/// March an integral boundary layer (Thwaites laminar -> Michel/forced transition ->
/// Head turbulent + Squire-Young TE drag) along a prescribed surface distribution
/// `(s_arr, x_arr, y_arr, ue_arr)` starting at stagnation (`s = 0`).
pub fn march_surface_boundary_layer(
  surface_name : String,
  s_arr : Array[Double],
  x_arr : Array[Double],
  y_arr : Array[Double],
  ue_arr : Array[Double],
  reynolds : Double,
  alpha_deg : Double,
  xtr_forced : Double,
  ncrit~ : Double = 9.0,
  transition_model~ : TransitionModel = EnEnvelope,
) -> SurfaceBoundaryLayer {
  let nu = 1.0 / reynolds
  let alpha = deg_to_rad(alpha_deg)
  let ca = @math.cos(alpha)
  let sa = @math.sin(alpha)
  let n = s_arr.length()
  let stations : Array[BoundaryLayerStation] = []
  if n < 2 {
    return {
      surface: surface_name,
      stations,
      transition_x: None,
      transition_s: None,
      forced_trip: false,
      laminar_separation_bubble: false,
      separation_x: None,
      te_theta: 0.0,
      te_delta_star: 0.0,
      te_h: 2.59,
      te_ue: 1.0,
      max_n_factor: 0.0,
      cd_squire_young: 0.0,
      cd_friction: 0.0,
    }
  }
  // Stagnation point initialization: theta_0 = sqrt(0.075 * nu / (du/ds)_0)
  let ds0 = max_double(s_arr[1] - s_arr[0], 1.0e-7)
  let ue1_init = max_double(ue_arr[1], 1.0e-4)
  let du0 = max_double((ue1_init - ue_arr[0]) / ds0, 0.5)
  let mut theta = (0.075 * nu / du0).sqrt()
  let mut h = 2.21
  let mut n_amp = 0.0
  let mut max_n = 0.0
  let mut is_turb = false
  let mut is_sep = false
  let mut trans_x : Double? = None
  let mut trans_s : Double? = None
  let mut forced_trip = false
  let mut lsb = false
  let mut sep_x : Double? = None
  let mut int_u5 = 0.0
  let mut cd_fric = 0.0
  let mut lam_prev = 0.085
  let mut michel_margin_prev = -1.0e9

  // Station 0 (stagnation)
  stations.push({
    s: s_arr[0],
    x: x_arr[0],
    y: y_arr[0],
    ue: ue_arr[0],
    theta,
    delta_star: h * theta,
    h,
    cf: 0.0,
    re_theta: ue_arr[0] * theta / nu,
    regime: Stagnation,
  })

  // Guard against the inviscid sharp-wedge corner singularity u_e ~ (1 - x)^(tau/(2pi - tau))
  // in the final 1.5% chord (x > 0.985): real viscous flow bridges the TE without infinite du/dx.
  let ue_eff = ue_arr.copy()
  let mut te_ref_ue = -1.0
  let mut te_ref_x = 0.985
  for i in 1..<n {
    if x_arr[i] <= 0.985 {
      te_ref_ue = ue_eff[i]
      te_ref_x = x_arr[i]
    } else if te_ref_ue > 0.0 {
      let floor_ue = te_ref_ue *
        max_double(0.95, 1.0 - 1.5 * (x_arr[i] - te_ref_x))
      if ue_eff[i] < floor_ue {
        ue_eff[i] = floor_ue
      }
    }
  }

  for i in 1..<n {
    let ds = max_double(s_arr[i] - s_arr[i - 1], 1.0e-9)
    let u_prev = max_double(ue_eff[i - 1], 1.0e-3)
    let u_curr = max_double(ue_eff[i], if i <= 2 { 1.0e-3 } else { 0.05 })
    let du_ds = (u_curr - u_prev) / ds
    let mut cf_curr = 0.0
    let mut regime : BoundaryLayerRegime = Laminar

    if !is_turb {
      let n_prev = n_amp
      let theta_prev_lam = theta
      let int_u5_prev = int_u5
      // Exact Simpson / 4-substep quadrature of u_e^5 along linear panel segment
      let mut seg_int = 0.0
      for k in 0..<4 {
        let ua = u_prev + k.to_double() / 4.0 * (u_curr - u_prev)
        let ub = u_prev + (k.to_double() + 1.0) / 4.0 * (u_curr - u_prev)
        let um = 0.5 * (ua + ub)
        seg_int += ds /
          24.0 *
          (@math.pow(ua, 5.0) + 4.0 * @math.pow(um, 5.0) + @math.pow(ub, 5.0))
      }
      int_u5 += seg_int
      let u6 = @math.pow(u_curr, 6.0)
      theta = min_double(
        (0.45 * nu * int_u5 / max_double(u6, 1.0e-12)).sqrt(),
        0.05,
      )
      let lam = theta * theta / nu * du_ds
      let re_s = u_curr * s_arr[i] / nu
      let re_theta = u_curr * theta / nu
      let h_lam = thwaites_h(lam)
      let dn = drela_dn_ds(h_lam, theta, re_theta) * ds
      n_amp += dn
      if n_amp > max_n {
        max_n = n_amp
      }

      // Check forced transition trip, selected natural transition model (e^N or Michel), or LSB
      let hit_forced = xtr_forced < 0.9999 && x_arr[i] >= xtr_forced && i > 1
      let hit_natural = match transition_model {
        EnEnvelope => n_amp >= ncrit && s_arr[i] > 0.005
        Michel => re_theta >= michel_re_theta_crit(re_s) && s_arr[i] > 0.005
      }
      let hit_lam_sep = lam <= -0.09 && i > 2

      if hit_forced || hit_natural || hit_lam_sep {
        is_turb = true
        // Sub-panel fractional transition interpolation eliminates 1-panel discrete jumps
        // in viscous-inviscid iteration when N(s), Michel, or lambda crosses threshold mid-panel.
        let mut frac = 1.0
        let michel_margin = re_theta - michel_re_theta_crit(re_s)
        if hit_forced {
          let dx_seg = x_arr[i] - x_arr[i - 1]
          if dx_seg.abs() > 1.0e-12 {
            frac = clamp_double((xtr_forced - x_arr[i - 1]) / dx_seg, 0.0, 1.0)
          }
          forced_trip = true
        } else if hit_natural && transition_model is EnEnvelope && dn > 1.0e-12 {
          frac = clamp_double((ncrit - n_prev) / dn, 0.0, 1.0)
        } else if hit_natural && transition_model is Michel {
          let d_margin = michel_margin - michel_margin_prev
          if michel_margin_prev < 0.0 && d_margin > 1.0e-9 {
            frac = clamp_double(-michel_margin_prev / d_margin, 0.0, 1.0)
          }
        } else if hit_lam_sep && lam_prev > -0.09 && lam_prev - lam > 1.0e-9 {
          frac = clamp_double((lam_prev + 0.09) / (lam_prev - lam), 0.0, 1.0)
        }
        let x_tr = x_arr[i - 1] + frac * (x_arr[i] - x_arr[i - 1])
        let s_tr = s_arr[i - 1] + frac * ds
        let u_tr = max_double(u_prev + frac * (u_curr - u_prev), 1.0e-3)
        trans_x = Some(x_tr)
        trans_s = Some(s_tr)
        let theta_tr = if frac < 0.999 {
          let int_part = int_u5_prev +
            frac *
            ds /
            6.0 *
            (
              @math.pow(u_prev, 5.0) +
              4.0 * @math.pow(0.5 * (u_prev + u_tr), 5.0) +
              @math.pow(u_tr, 5.0)
            )
          min_double(
            (0.45 * nu * int_part / max_double(@math.pow(u_tr, 6.0), 1.0e-12)).sqrt(),
            0.05,
          )
        } else {
          theta
        }
        let _ = theta_prev_lam
        let h_tr = if hit_forced {
          1.40
        } else if hit_lam_sep && !hit_natural {
          // Laminar separation bubble transition: modest momentum-thickness loss and reattachment
          lsb = true
          1.65
        } else {
          1.42
        }
        let theta_init = if lsb { theta_tr * 1.12 } else { theta_tr }
        let ds_rem = (1.0 - frac) * ds
        if ds_rem > 1.0e-7 {
          let (th_next, h_next, cf_next) = step_head_turbulent(
            theta_init, h_tr, u_tr, u_curr, ds_rem, nu,
          )
          theta = th_next
          h = h_next
          cf_curr = cf_next
        } else {
          theta = theta_init
          h = h_tr
          cf_curr = ludwieg_tillmann_cf(u_curr * theta / nu, h)
        }
        regime = Transition
      } else {
        h = h_lam
        lam_prev = lam
        michel_margin_prev = re_theta - michel_re_theta_crit(re_s)
        let l_val = thwaites_l(lam)
        cf_curr = 2.0 * nu * l_val / max_double(u_curr * theta, 1.0e-12)
        regime = Laminar
      }
    } else if !is_sep {
      let (th_next, h_next, cf_next) = step_head_turbulent(
        theta, h, u_prev, u_curr, ds, nu,
      )
      theta = th_next
      h = h_next
      cf_curr = cf_next
      if h >= 2.55 || cf_curr <= 1.0e-5 {
        is_sep = true
        sep_x = Some(x_arr[i])
        h = min_double(h, 2.85)
        cf_curr = 0.0
        regime = Separated
      } else {
        regime = Turbulent
      }
    } else {
      // Post-separation bounded wake-like growth to trailing edge
      let dth_sep = max_double(
        -(h + 2.0) * (theta / max_double(u_curr, 0.1)) * du_ds * ds,
        0.002 * ds,
      )
      theta = min_double(theta + clamp_double(dth_sep, 0.0, 0.05 * ds), 0.15)
      h = min_double(h + 0.15 * ds, 3.0)
      cf_curr = 0.0
      regime = Separated
    }

    // Integrate skin-friction drag component projected onto freestream direction:
    // Panel tangent along flow direction is (dx/ds, dy/ds); dot with (cos a, sin a)
    let dx = x_arr[i] - x_arr[i - 1]
    let dy = y_arr[i] - y_arr[i - 1]
    let cf_prev = stations[i - 1].cf
    let cf_avg = 0.5 * (cf_prev + cf_curr)
    // tau_w / (0.5 * rho * V_inf^2) = cf * (ue / V_inf)^2
    let u_mid = 0.5 * (u_prev + u_curr)
    let proj = (dx * ca + dy * sa) / ds
    cd_fric += cf_avg * u_mid * u_mid * max_double(proj, 0.0) * ds

    stations.push({
      s: s_arr[i],
      x: x_arr[i],
      y: y_arr[i],
      ue: u_curr,
      theta,
      delta_star: h * theta,
      h,
      cf: cf_curr,
      re_theta: u_curr * theta / nu,
      regime,
    })
  }

  // Squire-Young (1938) profile drag formula evaluated at trailing edge:
  // Cd_surface = 2 * theta_TE * (u_e_TE / V_inf)^((H_TE + 5) / 2)
  let last = stations[stations.length() - 1]
  // Use extrapolated/well-behaved TE edge velocity (avoid sharp-TE numerical dip right at last node)
  let te_ue = if stations.length() >= 3 {
    max_double(0.5 * (stations[stations.length() - 2].ue + last.ue), 0.65)
  } else {
    max_double(last.ue, 0.65)
  }
  let te_h_eff = clamp_double(last.h, 1.15, 2.8)
  let cd_sy = 2.0 * last.theta * @math.pow(te_ue, 0.5 * (te_h_eff + 5.0))
  // Ensure physical consistency: Squire-Young total drag >= skin-friction drag
  let cd_final = max_double(cd_sy, cd_fric)
  {
    surface: surface_name,
    stations,
    transition_x: trans_x,
    transition_s: trans_s,
    forced_trip,
    laminar_separation_bubble: lsb,
    separation_x: sep_x,
    te_theta: last.theta,
    te_delta_star: last.delta_star,
    te_h: last.h,
    te_ue,
    max_n_factor: max_n,
    cd_squire_young: cd_final,
    cd_friction: cd_fric,
  }
}

///|
/// Extract upper and lower surface arrays starting at stagnation point `(stag_x, stag_y)`
/// and marching downstream to the upper TE (index 0) and lower TE (index m-1).
/// Also returns node indices mapping each BL station back to airfoil contour nodes.
fn build_surface_branches(
  pts : Array[Point2D],
  gamma : Array[Double],
) -> (
  Array[Double],
  Array[Double],
  Array[Double],
  Array[Double],
  Array[Int32],
  Array[Double],
  Array[Double],
  Array[Double],
  Array[Double],
  Array[Int32],
) {
  let m = pts.length()
  let (sx, sy, split_i, _) = find_stagnation_point(pts, gamma)
  // Upper branch: stagnation -> split_i -> split_i - 1 -> ... -> 0
  let us : Array[Double] = [0.0]
  let ux : Array[Double] = [sx]
  let uy : Array[Double] = [sy]
  let uu : Array[Double] = [0.0]
  let uidx : Array[Int32] = [-1]
  let mut i = split_i
  while i >= 0 {
    let ds = hypot2(
      pts[i].x - ux[ux.length() - 1],
      pts[i].y - uy[uy.length() - 1],
    )
    if ds > 1.0e-9 {
      us.push(us[us.length() - 1] + ds)
      ux.push(pts[i].x)
      uy.push(pts[i].y)
      uu.push(gamma[i].abs())
      uidx.push(i)
    }
    i -= 1
  }
  // Lower branch: stagnation -> split_i + 1 -> split_i + 2 -> ... -> m - 1
  let ls : Array[Double] = [0.0]
  let lx : Array[Double] = [sx]
  let ly : Array[Double] = [sy]
  let lu : Array[Double] = [0.0]
  let lidx : Array[Int32] = [-1]
  for j in (split_i + 1)..<m {
    let ds = hypot2(
      pts[j].x - lx[lx.length() - 1],
      pts[j].y - ly[ly.length() - 1],
    )
    if ds > 1.0e-9 {
      ls.push(ls[ls.length() - 1] + ds)
      lx.push(pts[j].x)
      ly.push(pts[j].y)
      lu.push(gamma[j].abs())
      lidx.push(j)
    }
  }
  (us, ux, uy, uu, uidx, ls, lx, ly, lu, lidx)
}

///|
/// Solve potential flow with a streamfunction displacement offset `delta_psi[i]`
/// representing Lighthill wall transpiration (`psi_total - psi_0 = delta_psi[i]`).
fn PanelSolver::solve_with_streamfunction_offset(
  self : PanelSolver,
  conditions : FlowConditions,
  delta_psi : Array[Double],
  cl_inviscid_ref : Double,
) -> AeroResult raise AirfoilError {
  let alpha = deg_to_rad(conditions.alpha_deg)
  let ca = @math.cos(alpha)
  let sa = @math.sin(alpha)
  let pts = self.airfoil.points
  let m = self.n_nodes
  let eq_limit = if self.sharp_te { m - 1 } else { m }
  let rhs = Array::make(m + 1, 0.0)
  for i in 0..<eq_limit {
    rhs[i] = -(pts[i].y * ca - pts[i].x * sa) + delta_psi[i]
  }
  let sol = self.lu.solve(rhs, refine_steps=1)
  let gamma = Array::makei(m, i => sol[i])
  self.assemble_result(conditions, gamma, sol[m], rhs, cl_inviscid_ref)
}

///|
/// Run full aerodynamic analysis (inviscid or viscous with optional Lighthill VII coupling)
/// on a pre-factored `PanelSolver`.
pub fn PanelSolver::solve(
  self : PanelSolver,
  conditions : FlowConditions,
) -> AeroResult raise AirfoilError {
  conditions.validate()
  let inv = self.solve_inviscid(conditions)
  if !conditions.viscous {
    return inv
  }
  let pts = self.airfoil.points
  let m = self.n_nodes
  let mut current = inv
  let delta_psi = Array::make(m, 0.0)
  let max_iter = if conditions.coupled {
    conditions.max_viscous_iter
  } else {
    1
  }
  let omega = conditions.relaxation
  let mut converged = false
  let mut iters = 0
  let mut prev_cl = inv.cl
  let mut prev_cd = 0.0
  let mut upper_bl_opt : SurfaceBoundaryLayer? = None
  let mut lower_bl_opt : SurfaceBoundaryLayer? = None

  for iter in 1..<=max_iter {
    iters = iter
    let gamma = Array::makei(m, i => current.nodes[i].gamma)
    let (us, ux, uy, uu, uidx, ls, lx, ly, lu_arr, lidx) = build_surface_branches(
      pts, gamma,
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
    upper_bl_opt = Some(ubl)
    lower_bl_opt = Some(lbl)
    let cd_tot = ubl.cd_squire_young + lbl.cd_squire_young
    let cd_f = ubl.cd_friction + lbl.cd_friction
    let cd_p = max_double(0.0, cd_tot - cd_f)

    if !conditions.coupled {
      converged = true
      let ld = if cd_tot > 1.0e-9 { Some(current.cl / cd_tot) } else { None }
      return {
        ..current,
        cd: cd_tot,
        cd_friction: cd_f,
        cd_pressure: cd_p,
        lift_to_drag: ld,
        viscous_iterations: 1,
        converged: true,
        upper_bl: upper_bl_opt,
        lower_bl: lower_bl_opt,
      }
    }

    // Smooth chordwise displacement-surface VII coupling:
    // Sample upper & lower delta*(x) onto a uniform chordwise grid, smooth to eliminate
    // transition step kinks, and decompose into full-strength viscous decambering plus
    // smooth closed displacement thickening: delta_psi = -dy_eff * cos(alpha).
    fn sample_bl_delta_star(bl : SurfaceBoundaryLayer, x_q : Double) -> Double {
      let st = bl.stations
      let n_st = st.length()
      if n_st == 0 {
        return 0.0
      }
      if x_q <= st[0].x {
        return min_double(st[0].delta_star, 0.05)
      }
      for k in 0..<(n_st - 1) {
        let xa = st[k].x
        let xb = st[k + 1].x
        if (x_q >= xa && x_q <= xb) || (x_q >= xb && x_q <= xa) {
          let dx = xb - xa
          let t = if dx.abs() <= 1.0e-12 { 0.5 } else { (x_q - xa) / dx }
          let ds = st[k].delta_star +
            clamp_double(t, 0.0, 1.0) *
            (st[k + 1].delta_star - st[k].delta_star)
          return min_double(ds, 0.05)
        }
      }
      min_double(st[n_st - 1].delta_star, 0.05)
    }
    let grid_n = 21
    let dsu = Array::makei(grid_n, k => {
      let xq = k.to_double() / (grid_n - 1).to_double()
      sample_bl_delta_star(ubl, xq)
    })
    let dsl = Array::makei(grid_n, k => {
      let xq = k.to_double() / (grid_n - 1).to_double()
      sample_bl_delta_star(lbl, xq)
    })
    // Taper out the unphysical sharp-TE inviscid corner dip in the last grid cell
    dsu[grid_n - 1] = dsu[grid_n - 2]
    dsl[grid_n - 1] = dsl[grid_n - 2]
    for _ in 0..<6 {
      let nu_g = dsu.copy()
      let nl_g = dsl.copy()
      for k in 1..<(grid_n - 1) {
        nu_g[k] = 0.25 * dsu[k - 1] + 0.5 * dsu[k] + 0.25 * dsu[k + 1]
        nl_g[k] = 0.25 * dsl[k - 1] + 0.5 * dsl[k] + 0.25 * dsl[k + 1]
      }
      for k in 1..<(grid_n - 1) {
        dsu[k] = nu_g[k]
        dsl[k] = nl_g[k]
      }
    }
    fn interp_grid(arr : Array[Double], x_q : Double) -> Double {
      let xc = clamp_double(x_q, 0.0, 1.0)
      let pos = xc * (grid_n - 1).to_double()
      let idx = pos.to_int()
      if idx >= grid_n - 1 {
        return arr[grid_n - 1]
      }
      let frac = pos - idx.to_double()
      arr[idx] + frac * (arr[idx + 1] - arr[idx])
    }
    let ca_v = @math.cos(deg_to_rad(conditions.alpha_deg))
    let le_idx = leading_edge_index(pts)
    let target_dpsi = Array::make(m, 0.0)
    for i in 0..<m {
      let xc = clamp_double(pts[i].x, 0.0, 1.0)
      let du_x = interp_grid(dsu, xc)
      let dl_x = interp_grid(dsl, xc)
      let dy_camber = 0.5 * (du_x - dl_x)
      let dy_thick = 0.5 * (du_x + dl_x) * @math.sin(pi * xc)
      let dy_eff = if i == 0 || i == m - 1 {
        dy_camber
      } else if i < le_idx {
        dy_camber + dy_thick
      } else if i > le_idx {
        dy_camber - dy_thick
      } else {
        dy_camber
      }
      target_dpsi[i] = -dy_eff * ca_v
    }
    let _ = uidx
    let _ = lidx
    let omega_eff = if iter > 10 {
      omega * 0.45
    } else if iter > 6 {
      omega * 0.70
    } else {
      omega
    }
    for i in 0..<m {
      delta_psi[i] = (1.0 - omega_eff) * delta_psi[i] +
        omega_eff * target_dpsi[i]
    }
    current = self.solve_with_streamfunction_offset(
      conditions,
      delta_psi,
      inv.cl,
    )
    let dcl = (current.cl - prev_cl).abs()
    let dcd = (cd_tot - prev_cd).abs()
    prev_cl = current.cl
    prev_cd = cd_tot
    if iter >= 2 && dcl < 2.0e-4 && dcd < 2.0e-5 {
      converged = true
      break
    }
  }
  // Final BL pass on converged coupled velocity distribution
  let gamma_f = Array::makei(m, i => current.nodes[i].gamma)
  let (us, ux, uy, uu, _, ls, lx, ly, lu_arr, _) = build_surface_branches(
    pts, gamma_f,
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
  let cd_tot = ubl.cd_squire_young + lbl.cd_squire_young
  let cd_f = ubl.cd_friction + lbl.cd_friction
  let cd_p = max_double(0.0, cd_tot - cd_f)
  let ld = if cd_tot > 1.0e-9 { Some(current.cl / cd_tot) } else { None }
  {
    ..current,
    cd: cd_tot,
    cd_friction: cd_f,
    cd_pressure: cd_p,
    lift_to_drag: ld,
    viscous_iterations: iters,
    converged,
    upper_bl: Some(ubl),
    lower_bl: Some(lbl),
  }
}

///|
/// Convenience single-call aerodynamic analysis (inviscid or viscous).
pub fn analyze(
  airfoil : Airfoil,
  conditions : FlowConditions,
) -> AeroResult raise AirfoilError {
  let solver = PanelSolver::build(airfoil)
  solver.solve(conditions)
}

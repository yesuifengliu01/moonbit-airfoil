///|
test "SplitMix64 PRNG is deterministic and produces uniform [0,1) and zero-mean Gaussian samples" {
  let r1 = @airfoil.SplitMix64::new(0x123456789ABCDEF0UL)
  let r2 = @airfoil.SplitMix64::new(0x123456789ABCDEF0UL)
  for _ in 0..<20 {
    assert_eq(r1.next_u64(), r2.next_u64())
  }
  let mut u_sum = 0.0
  let mut g_sum = 0.0
  let mut g_sq = 0.0
  let n = 1000
  for _ in 0..<n {
    let u = r1.next_uniform()
    assert_true(u >= 0.0 && u < 1.0)
    u_sum += u
    let g = r1.next_normal()
    g_sum += g
    g_sq += g * g
  }
  let u_mean = u_sum / n.to_double()
  let g_mean = g_sum / n.to_double()
  let g_std = (g_sq / n.to_double() - g_mean * g_mean).sqrt()
  assert_true((u_mean - 0.5).abs() < 0.05)
  assert_true(g_mean.abs() < 0.12)
  assert_true((g_std - 1.0).abs() < 0.12)
}

///|
test "OAT tolerance sensitivity quantifies RSS bounds and leading-edge roughness drag penalty" {
  let foil = @airfoil.Airfoil::naca4("2412", n_panels=80)
  let cond = @airfoil.FlowConditions::viscous(4.0, 2.0e6)
  let rep = @airfoil.run_tolerance_sensitivity(foil, cond)
  assert_eq(rep.items.length(), 4)
  assert_true(rep.rss_cl_sigma > 0.01 && rep.rss_cl_sigma < 0.1)
  assert_true(rep.rss_cd_sigma > 0.0)
  assert_true(rep.rss_ld_sigma > 0.0)
  // Leading-edge roughness trip at x/c = 0.08 causes a clear drag increase and L/D drop
  assert_true(rep.roughness_cd_penalty_pct > 15.0)
  assert_true(rep.roughness_ld_loss_pct > 10.0)
  assert_true(rep.dominant_cd_driver != "none")
}

///|
test "SplitMix64 Monte Carlo manufacturing & roughness study is reproducible and computes yield" {
  let foil = @airfoil.Airfoil::naca4("2412", n_panels=64)
  let cond = @airfoil.FlowConditions::viscous(4.0, 2.0e6)
  let mc1 = @airfoil.run_monte_carlo_tolerance(
    foil,
    cond,
    n_trials=20,
    seed=0xCAFEBABE12345678UL,
    min_cl_spec=Some(0.55),
    max_cd_spec=Some(0.012),
    min_ld_spec=Some(60.0),
  )
  let mc2 = @airfoil.run_monte_carlo_tolerance(
    foil,
    cond,
    n_trials=20,
    seed=0xCAFEBABE12345678UL,
    min_cl_spec=Some(0.55),
    max_cd_spec=Some(0.012),
    min_ld_spec=Some(60.0),
  )
  assert_eq(mc1.trials_converged, 20)
  // Exact reproducibility with same seed
  assert_eq(mc1.cl_dist.mean, mc2.cl_dist.mean)
  assert_eq(mc1.cd_dist.p90, mc2.cd_dist.p90)
  assert_eq(mc1.ld_dist.p10, mc2.ld_dist.p10)
  assert_eq(mc1.yield_pass_count, mc2.yield_pass_count)
  // Ordered quantile invariants
  assert_true(mc1.cl_dist.min_val <= mc1.cl_dist.p10)
  assert_true(mc1.cl_dist.p10 <= mc1.cl_dist.p50)
  assert_true(mc1.cl_dist.p50 <= mc1.cl_dist.p90)
  assert_true(mc1.cl_dist.p90 <= mc1.cl_dist.max_val)
  assert_true(mc1.cd_dist.min_val <= mc1.cd_dist.p50)
  assert_true(mc1.cd_dist.p50 <= mc1.cd_dist.max_val)
  assert_true(mc1.yield_pass_rate >= 0.0 && mc1.yield_pass_rate <= 1.0)
}

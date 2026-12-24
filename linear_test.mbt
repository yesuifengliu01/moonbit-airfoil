///|
test "LUFactor solves multi-RHS mixed-scale systems to machine precision" {
  // Mixed row scales (1e-6 vs 1e6) where unscaled pivoting degrades
  let a = [1.0e-6, 1.0e-6, 2.0e-6, 1.0e6, 2.0e6, -1.0e6, 2.0, -1.0, 3.0]
  let lu = @airfoil.LUFactor::factorize(a, 3)
  // Exact solution x1 = [1, 2, 3]
  let b1 = [9.0e-6, 2.0e6, 9.0]
  let x1 = lu.solve(b1, refine_steps=2)
  assert_true((x1[0] - 1.0).abs() < 1.0e-12)
  assert_true((x1[1] - 2.0).abs() < 1.0e-12)
  assert_true((x1[2] - 3.0).abs() < 1.0e-12)
  assert_true(lu.residual_inf(x1, b1) < 1.0e-9)

  // Reuse same LU factorization for second RHS: x2 = [-2, 0.5, 4]
  let b2 = [6.5e-6, -5.0e6, 7.5]
  let x2 = lu.solve(b2, refine_steps=2)
  assert_true((x2[0] + 2.0).abs() < 1.0e-12)
  assert_true((x2[1] - 0.5).abs() < 1.0e-12)
  assert_true((x2[2] - 4.0).abs() < 1.0e-12)
}

///|
test "LUFactor rejects singular matrix" {
  let singular = [1.0, 2.0, 3.0, 2.0, 4.0, 6.0, 0.0, 1.0, 1.0]
  let mut caught = false
  try {
    let _ = @airfoil.solve_linear_system(singular, [1.0, 2.0, 3.0], 3)
  } catch {
    @airfoil.SingularSystem(_) => caught = true
    _ => ()
  }
  assert_true(caught)
}

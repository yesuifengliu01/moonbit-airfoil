///|
/// Reusable dense LU factorization (PA = LU) with scaled partial pivoting and
/// iterative refinement for repeated multi-RHS aerodynamic solves.
pub struct LUFactor {
  n : Int32
  lu : Array[Double]
  piv : Array[Int32]
  orig : Array[Double]
}

///|
/// Factorize a row-major `n x n` dense matrix `a` using scaled partial pivoting.
pub fn LUFactor::factorize(
  a : Array[Double],
  n : Int32,
) -> LUFactor raise AirfoilError {
  if n <= 0 || a.length() != n * n {
    raise InvalidParameter(
      "matrix dimensions mismatch: expected " +
      (n * n).to_string() +
      " entries, got " +
      a.length().to_string(),
    )
  }
  let lu = a.copy()
  let orig = a.copy()
  let piv = Array::makei(n, i => i)
  let scale = Array::make(n, 0.0)
  for i in 0..<n {
    let mut row_max = 0.0
    let base = i * n
    for j in 0..<n {
      let v = lu[base + j].abs()
      if !is_finite(v) {
        raise SingularSystem("non-finite matrix entry at row " + i.to_string())
      }
      if v > row_max {
        row_max = v
      }
    }
    if row_max <= 1.0e-30 {
      raise SingularSystem("zero row in linear system at row " + i.to_string())
    }
    scale[i] = 1.0 / row_max
  }
  for k in 0..<n {
    let mut best_row = k
    let mut best_val = 0.0
    for i in k..<n {
      let cand = lu[i * n + k].abs() * scale[i]
      if cand > best_val {
        best_val = cand
        best_row = i
      }
    }
    if best_val <= 1.0e-15 {
      raise SingularSystem(
        "singular or nearly singular matrix at pivot column " + k.to_string(),
      )
    }
    if best_row != k {
      let rk = k * n
      let rb = best_row * n
      for j in 0..<n {
        let tmp = lu[rk + j]
        lu[rk + j] = lu[rb + j]
        lu[rb + j] = tmp
      }
      let tp = piv[k]
      piv[k] = piv[best_row]
      piv[best_row] = tp
      let ts = scale[k]
      scale[k] = scale[best_row]
      scale[best_row] = ts
    }
    let pivot = lu[k * n + k]
    let inv_piv = 1.0 / pivot
    let rk = k * n
    for i in (k + 1)..<n {
      let ri = i * n
      let factor = lu[ri + k] * inv_piv
      lu[ri + k] = factor
      if factor != 0.0 {
        for j in (k + 1)..<n {
          lu[ri + j] = lu[ri + j] - factor * lu[rk + j]
        }
      }
    }
  }
  { n, lu, piv, orig, }
}

///|
/// Forward and backward substitution using the stored PA = LU factorization.
fn LUFactor::solve_raw(self : LUFactor, rhs : Array[Double]) -> Array[Double] {
  let n = self.n
  let x = Array::make(n, 0.0)
  for i in 0..<n {
    let mut sum = rhs[self.piv[i]]
    let ri = i * n
    for j in 0..<i {
      sum -= self.lu[ri + j] * x[j]
    }
    x[i] = sum
  }
  let mut i = n - 1
  while i >= 0 {
    let mut sum = x[i]
    let ri = i * n
    for j in (i + 1)..<n {
      sum -= self.lu[ri + j] * x[j]
    }
    x[i] = sum / self.lu[ri + i]
    i -= 1
  }
  x
}

///|
/// Solve `A x = rhs` using the cached LU factors, optionally applying `refine_steps`
/// of iterative refinement against the original matrix `A`.
pub fn LUFactor::solve(
  self : LUFactor,
  rhs : Array[Double],
  refine_steps~ : Int32 = 1,
) -> Array[Double] raise AirfoilError {
  let n = self.n
  if rhs.length() != n {
    raise InvalidParameter(
      "RHS vector length mismatch: expected " +
      n.to_string() +
      ", got " +
      rhs.length().to_string(),
    )
  }
  let x = self.solve_raw(rhs)
  for _ in 0..<refine_steps {
    let res = Array::make(n, 0.0)
    for i in 0..<n {
      let mut ax = 0.0
      let ri = i * n
      for j in 0..<n {
        ax += self.orig[ri + j] * x[j]
      }
      res[i] = rhs[i] - ax
    }
    let dx = self.solve_raw(res)
    for i in 0..<n {
      x[i] = x[i] + dx[i]
    }
  }
  x
}

///|
/// Compute the infinity-norm residual `max_i |(A x - b)_i|`.
pub fn LUFactor::residual_inf(
  self : LUFactor,
  x : Array[Double],
  rhs : Array[Double],
) -> Double {
  let n = self.n
  let mut max_r = 0.0
  for i in 0..<n {
    let mut ax = 0.0
    let ri = i * n
    for j in 0..<n {
      ax += self.orig[ri + j] * x[j]
    }
    let err = (ax - rhs[i]).abs()
    if err > max_r {
      max_r = err
    }
  }
  max_r
}

///|
/// Convenience helper to factorize and solve a single dense linear system `A x = b`.
pub fn solve_linear_system(
  a : Array[Double],
  b : Array[Double],
  n : Int32,
) -> Array[Double] raise AirfoilError {
  let lu = LUFactor::factorize(a, n)
  lu.solve(b)
}

# Verification & Cross-Backend Validation Report

Environment verified locally:
- **MoonBit SDK**: `moonc v1.0.0-rc1+3c0520448`, `moon 0.1.20261126`, `moonrun 0.1.20261126`
- **Node.js**: `24.18.0`
- **Python / NumPy**: `Python 3.13.9`, `NumPy 2.5.1`
- **Codebase Scale**: 22 MoonBit source files (**8,986 LOC**) + 16 test files (**2,191 LOC**) = **11,177 MoonBit LOC**, zero third-party runtime dependencies, zero C FFI.

## 1. Compiler, Format, Interface & Test Matrix

- `python tools/check-moonc-version.py`: `moonc 1.0.0-rc1` passes (`>= 1.0.0-rc1`)
- `moon fmt --check`: 0 formatting diffs
- `moon info --target wasm-gc`: `.mbti` public interface strictly up to date
- `moon check --target all --deny-warn`: 0 warnings, 0 errors
- `moon test --target js --deny-warn`: **89 / 89 passed** (74 blackbox unit/integration tests + 8 whitebox invariant tests + 7 executable `README.mbt.md` doctests)
- `moon test --target wasm-gc --deny-warn`: **89 / 89 passed**
- `moon test --target native --deny-warn`: **89 / 89 passed**
- `moon build --target {js,wasm-gc,native} --release --deny-warn`: all 3 release targets built cleanly

## 2. Independent 5-Oracle Python + NumPy Verification (`verification/verify_oracle.py`)

### 2.1 Single-Element Linear-Vorticity Panel Oracle (5 Airfoils, 140 Panels Each)
Independent NumPy matrix assembly + LAPACK `np.linalg.solve` across `naca0012` (5°), `naca2412` (4°), `naca4412` (3°), `joukowsky_sym` (5°), `joukowsky_cam` (4°):

| Metric | Max Observed Error vs NumPy | Gate Tolerance |
| --- | ---: | ---: |
| Lift coefficient `Cl` | `3.08e-14` | `< 1.0e-11` |
| Pitching moment `Cm_c/4` | `7.19e-15` | `< 1.0e-11` |
| Nodal `Cp` (all 705 nodes) | `1.30e-10` | `< 1.0e-9` |

### 2.2 Multi-Element 2-Body Slotted Flap Oracle (`NACA 2412` + 28%-Chord `NACA 0012` Flap at 22°)
- Total lift `CL_total = 2.273667`
- `|ΔCL_total| = 7.59e-14`, `|ΔCM_total| = 2.98e-14`, `max |ΔCL_element| = 4.71e-14`

### 2.3 Exact Method-of-Images Ground-Effect Oracle (`NACA 2412`, `alpha = 6°`, `h/c = 0.25`)
- Ground-effect lift `CL = 1.102583`, lift ratio `CL / CL_∞ = 1.1238` (+12.4%)
- `|ΔCL| = 8.82e-14`, `|ΔCM_c/4| = 2.37e-14`, ground streamline residual `max_x |ψ(x, -h) + h| = 3.28e-15`

### 2.4 Prandtl 3D Finite-Wing Lifting-Line Oracle (Tapered `AR = 8`, `-2°` Washout, 25 Odd Terms)
- `CL_3D = 0.589665`, Oswald efficiency `e = 0.981047`
- `|ΔCL_3D| = 0.0`, `|ΔCDi| = 0.0`, `|Δe| = 0.0` (exact IEEE-754 match)

### 2.5 Three-Backend Cross-Parity & Release Timings (`examples/public_consumer`)
Executed identical compiled release binaries across Node.js (`js`), `moonrun` (`wasm-gc`), and native executable (`native`), covering **37** numeric/boolean output fields (panel, Drela $e^N$, wake drag, multi-element, ground effect, CST, Levenberg-Marquardt DLS inverse $C_p$, Glauert thin-airfoil, Prandtl 3D wing, and SplitMix64 Monte Carlo):
- **Max cross-backend relative difference across all 37 fields**: **`6.05e-11`** (all 36 unit-scale fields `< 1e-11`)
- **All 6-check physics audit certificates**: `all_audits_passed == true` on all 3 backends
- **End-to-end release timings (process wall time)**: Wasm-GC `170.6 ms`, Native `197.4 ms`, JS `277.8 ms`

## 3. Exact Analytical & Whitebox Physics Benchmarks

- **256-Point Gauss-Legendre Quadrature Whitebox Check (`invariants_wbtest.mbt`)**: Analytical vortex `(a, b)` and source streamfunction kernels match numerical quadrature to `< 1e-12`; exact on-panel singular limits match to `< 1e-13`.
- **Joukowsky Conformal Mapping** (`140` panels): Symmetric `α = 5°` relative `Cl` error **`0.0217%`**; Cambered `α = 4°` relative `Cl` error **`0.802%`**.
- **Exact Prandtl Elliptic 3D Wing**: `CL_3D`, `CL_alpha_3D`, `CDi`, and Oswald `e = 1.0` match closed-form analytical theory to `< 1e-12`; all higher modes `A_3 .. A_49 < 1e-12`.
- **Flat-Plate Boundary Layers & Wake Momentum Cross-Check**: Thwaites vs Blasius `< 2%`; Head + Ludwieg-Tillmann vs Schlichting `< 8%`; `integrate_wake_drag` agrees with Squire-Young within `< 8%`; Drela $e^N$ transition responds monotonically across `Ncrit = 3, 9, 12`.
- **Kulfan CST & DLS Inverse Design**: Bernstein partition of unity `< 1e-13`; order-6 fit RMS `2.17e-4` on NACA 2412; Levenberg-Marquardt inverse `Cp` designer reduces RMS error by **`50.6×`** in 2 iterations (`0.133 -> 0.00263`).
- **15 Built-In Benchmarks × 6-Check Physics Audit**: **`30 / 30`** (`15` inviscid + `15` viscous coupled) passed.

## 4. CLI & Packaging Gates

- `tools/ci-consumers.py`: **37 / 37** real Node.js CLI process invocations passed covering all **20** subcommands (including `inverse-cp`), `--stdin`, `--ncrit`, `--transition`, `--audit-gate`, atomic exclusive `--save` (plus `EEXIST` non-overwrite protection), UTF-8 rejection, and closed stdout handling.
- `tools/ci-package.py`: Verified `yesuifengliu-airfoil-0.1.1.zip` (**62** entries, exact OSI Apache-2.0 `LICENSE` SHA-256, complete MoonBit sources, zero forbidden artifacts) and rejected all **7** adversarial archive mutants.

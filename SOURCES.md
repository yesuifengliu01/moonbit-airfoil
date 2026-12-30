# Sources, Methodology References & Licensing

## Originality Statement

All MoonBit source files, CLI wrappers, SVG/HTML renderers, fixtures, and verification scripts in `yesuifengliu/airfoil` are original clean-room implementations authored under the **Apache-2.0** license (`LICENSE`). No third-party aerodynamic code (such as XFOIL Fortran source) is copied, translated, or linked. The runtime package depends solely on `moonbitlang/core`.

## Aerodynamic & Numerical References

1. **NACA 4-Digit & 5-Digit Geometry**: I. H. Abbott & A. E. von Doenhoff, *Theory of Wing Sections*, Dover Publications (1959).
2. **Joukowsky & Kármán-Trefftz Conformal Mapping**: L. M. Milne-Thomson, *Theoretical Aerodynamics* (4th ed.); J. Katz & A. Plotkin, *Low-Speed Aerodynamics*, Cambridge University Press (2001).
3. **Linear-Strength Vortex Streamfunction Panel Method, Multi-Element Coupling & Blunt-TE Closure**: M. Drela, "XFOIL: An Analysis and Design System for Low Reynolds Number Airfoils," *Low Reynolds Number Aerodynamics*, Springer Lecture Notes in Engineering Vol. 54, pp. 1–12 (1989); J. Moran, *An Introduction to Theoretical and Computational Aerodynamics*, Dover (1984).
4. **Method-of-Images 2D Ground Effect**: S. Tomotika, T. Nagamiya & Y. Takenouti, "The Lift on a Flat Plate Placed Near a Plane Wall," *Report of the Aeronautical Research Institute, Tokyo Imperial University*, No. 97 (1933); J. Katz & A. Plotkin, *Low-Speed Aerodynamics*, Ch. 11.
5. **Subsonic Compressibility & Critical Mach**: H. S. Tsien, "Two-Dimensional Subsonic Flow of Compressible Fluids," *J. Aeronautical Sciences*, 6(10), 399–407 (1939); J. D. Anderson, *Fundamentals of Aerodynamics*.
6. **Laminar Boundary Layer (Thwaites Method)**: B. Thwaites, "Approximate Calculation of the Laminar Boundary Layer," *Aeronautical Quarterly*, 1, 245–280 (1949); T. Cebeci & P. Bradshaw, *Momentum Transfer in Boundary Layers* (1977).
7. **Natural Transition ($e^N$ Envelope & Michel Criterion)**: M. Drela & M. B. Giles, "Viscous-Inviscid Analysis of Transonic and Low Reynolds Number Airfoils," *AIAA Journal*, 25(10), 1347–1355 (1987); L. M. Mack, "Transition Prediction and Linear Stability Theory," AGARD CP-224 (1977); R. Michel, ONERA Report 1/1578A (1951).
8. **Turbulent Boundary Layer (Head Entrainment & Ludwieg-Tillmann Skin Friction)**: M. R. Head, ARC R&M 3152 (1958); H. Ludwieg & W. Tillmann, *Ingenieur-Archiv*, 17, 288–299 (1949).
9. **Profile Drag & Wake Momentum Integration**: H. B. Squire & A. D. Young, "The Calculation of the Profile Drag of Aerofoils," ARC R&M 1838 (1938).
10. **Kulfan CST Parameterization**: B. M. Kulfan, "Universal Parametric Geometry Representation Method," *Journal of Aircraft*, 45(1), 142–158 (2008).
11. **Damped Least-Squares (Levenberg-Marquardt) Optimization**: K. Levenberg (1944); D. W. Marquardt, *SIAM J. Appl. Math.*, 11(2), 431–441 (1963).
12. **Thin-Airfoil & Prandtl Finite-Wing Lifting-Line Theory**: H. Glauert, *The Elements of Aerofoil and Airscrew Theory*, Cambridge University Press (1926); L. Prandtl, *Tragflügeltheorie* (1918).
13. **Deterministic PRNG**: G. L. Steele Jr., D. Lea & C. H. Flood, "Fast Splittable Pseudorandom Number Generators" (SplitMix64), OOPSLA (2014).
14. **Coordinate Formats**: Standard UIUC Selig & Lednicer `.dat` ASCII coordinate conventions.

## File-by-File Distribution-Rights & Provenance Inventory

Every source directory, built-in benchmark preset, example `.dat` fixture, CLI wrapper, and offline verification script in `yesuifengliu/airfoil` is classified under an explicit 3-tier provenance and redistribution basis:

| Repository Path / Asset | Tier & Provenance | License / Redistribution Basis | Included in `mooncakes.io` Archive? |
| :--- | :--- | :--- | :---: |
| `*.mbt` (22 source + 16 test files), `cmd/**`, `js/**`, `README.mbt.md` | **Tier 1 (Original Clean-Room Implementation)** — authored in pure MoonBit 1.0 from public textbook equations; zero XFOIL Fortran or third-party code copied or linked | Apache-2.0 (`LICENSE`), unrestricted redistribution | **Yes** |
| `benchmarks.mbt` (14 analytical presets: `naca0009`..`naca24112`, `joukowsky_*`, `karman_trefftz`, `naca2412_flap10`) | **Tier 2 / Public-Domain Closed-Form Equations** — dynamically evaluated at runtime from Abbott & von Doenhoff (1959) NACA 4/5-digit and conformal-mapping formulas (zero scraped coordinate tables) | Apache-2.0 (`LICENSE`), mathematical formulas uncopyrightable & public domain | **Yes** |
| `benchmarks.mbt` / `cst_optimizer.mbt` (`cst_supercritical` / `CST-Supercritical-115`) | **Tier 1 (Original Synthetic)** — 6-weight synthetic Kulfan CST preset authored directly for this package | Apache-2.0 (`LICENSE`), unrestricted redistribution | **Yes** |
| `examples/naca2412.dat` | **Tier 1 (Original Analytical Generation)** — 120-panel Selig format generated directly by this package's closed-TE NACA 4-digit formula (NOT copied from UIUC Airfoil Database or XFOIL) | Apache-2.0 (`LICENSE`), unrestricted redistribution | **Yes** |
| `examples/naca0012_lednicer.dat` | **Tier 1 (Original Analytical Generation)** — 120-panel Lednicer format generated directly by this package's closed-TE NACA 0012 formula (`max \|dy\| = 5.48e-7` rounding vs analytical curve; NOT copied from UIUC) | Apache-2.0 (`LICENSE`), unrestricted redistribution | **Yes** |
| `examples/public_consumer/{moon.pkg,main.mbt,pkg.generated.mbti}` | **Tier 1 (Original Synthetic)** — sub-package inheriting root `moon.mod` `Apache-2.0` license; standalone `moon work` test harness also emits `license = "Apache-2.0"` | Apache-2.0 (`LICENSE`), unrestricted redistribution | **Yes** |
| `tools/airfoil.cjs` | **Tier 1 (Original Synthetic)** — zero-dependency Node.js CLI wrapper (20 subcommands) | Apache-2.0 (`LICENSE`), unrestricted redistribution | **Yes** |
| `tools/*.py` (`bench_perf.py`, `check-moonc-version.py`, `ci-*.py`) | **Tier 1 (Original Repo Tooling)** — repository CI, benchmark & packaging verification scripts | Apache-2.0 (`LICENSE`), excluded from published package via `.moonignore` | **No** (excluded by `.moonignore`) |
| `verification/verify_oracle.py` | **Tier 1 (Original Offline Harness)** — independent Python + NumPy solver run strictly offline & in CI | Apache-2.0 (`LICENSE`), excluded from published package via `.moonignore` and enforced by `tools/ci-package.py` | **No** (excluded by `.moonignore`) |

No third-party copyrighted coordinate databases (e.g. scraped UIUC archives), proprietary airfoil catalogs, `CC-BY-NC`, `GPL`/`LGPL` source code, or `All Rights Reserved` files are stored in this repository or shipped in any published archive.

## External Offline Verification Tooling (Not Bundled)

- **Python 3 + NumPy** (`verification/verify_oracle.py`, NumPy license: `BSD-3-Clause`): used strictly offline and in CI to independently solve single-element, multi-element, ground-effect, and 3D lifting-line systems and verify three-backend parity. Root `.moonignore` excludes `verification/` and `tools/*.py` from `moon package`, and `tools/ci-package.py` mechanically rejects any archive containing `verification/` or `.py` entries, guaranteeing zero Python code or external binaries are packaged into `mooncakes.io` artifacts.

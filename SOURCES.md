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

## External Offline Verification Tooling (Not Bundled)

- **Python 3 + NumPy** (`verification/verify_oracle.py`, NumPy license: `BSD-3-Clause`): used strictly offline and in CI to independently solve single-element, multi-element, ground-effect, and 3D lifting-line systems and verify three-backend parity. Not imported, linked, or packaged into MoonBit runtime artifacts.

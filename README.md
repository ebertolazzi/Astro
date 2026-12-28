<p align="center">
  <img src="icon.png" alt="Astro" width="220">
</p>

<h1 align="center">Astro</h1>

<p align="center">
  <b>A C++20 library for Keplerian orbits, Lambert problems and minimum ΔV transfers, with a MATLAB interface.</b>
</p>

<p align="center">
  <img src="https://img.shields.io/badge/C%2B%2B-20-blue.svg" alt="C++20">
  <img src="https://img.shields.io/badge/CMake-3.28%2B-informational.svg" alt="CMake 3.28+">
  <img src="https://img.shields.io/badge/license-BSD--2--Clause-green.svg" alt="BSD 2-Clause">
  <a href="https://ebertolazzi.github.io/Astro"><img src="https://img.shields.io/badge/docs-online-orange.svg" alt="Documentation"></a>
</p>

---

**Astro** describes a body on a Keplerian orbit around a central attractor
(the Sun by default) and evaluates everything you need for trajectory design:

- **orbital elements**: classical Keplerian $(a, e, i, \Omega, \omega)$ and
  modified equinoctial $(p, f, g, h, k)$, prograde or retrograde, with the
  conversions between them and Cartesian states;
- **state at any time**: position, velocity, acceleration and jerk, also as
  automatic-differentiation duals;
- **anomalies**: mean, eccentric, hyperbolic and true, the Kepler equation
  for elliptic and hyperbolic orbits, mean and true longitude;
- **frames**: RTN (radial, transverse, normal), orbital plane, local frame;
- **sensitivities**: gradients and Jacobians of anomalies, radius, position
  and velocity with respect to the equinoctial elements;
- **Lambert problem**: multi-revolution solver (Izzo, with Lancaster–Blanchard–Gooding
  as robust fallback) and minimum/maximum distance along the arc;
- **minimum ΔV**: optimal two-impulse rendezvous between two states and
  scans over departure/arrival windows;
- **perturbed dynamics** (`Dynamics.hxx`): quaternionic orbital elements
  (nonsingular for any inclination) and Gauss variational equations in
  Cartesian, Keplerian, modified equinoctial and quaternionic elements, for a
  perturbing acceleration given in the RTN frame;
- **environment** (`Environment.hxx`): J2 and exponential-atmosphere drag
  accelerations, Julian dates, analytic direction of the Sun, Earth magnetic
  dipole field, planetary constants (Sun, Earth, Moon) in `Units.hxx`.

Lengths are in **AU**, times in **days**, angles in **radians**
(`Units.hxx` has the conversions and `muSun_UA3DAY2`).

```cpp
#include "Astro.hh"
using namespace AstroLib;

Astro earth, mars;
// name, t0 [day], a [AU], e, Omega, omega, i, M0 [rad], mu  (illustrative values)
earth.setup_Keplerian( "Earth", 0, 1.000, 0.0167, 0.000, 1.796, 0.000, 0, muSun_UA3DAY2 );
mars .setup_Keplerian( "Mars",  0, 1.524, 0.0934, 0.865, 5.000, 0.032, 0, muSun_UA3DAY2 );

real_type t1 = 0, t2 = 250;                 // departure and arrival [day]
dvec3_t R1, W1, R2, W2, V1, V2;
earth.position_and_velocity( t1, R1, W1 );
mars .position_and_velocity( t2, R2, W2 );

// transfer arc from R1 to R2 in t2-t1 days, zero complete revolutions
Lambert( R1, R2, t2 - t1, 0, muSun_UA3DAY2, V1, V2 );
real_type DV = (V1 - W1).norm() + (W2 - V2).norm();   // [AU/day]
```

## Documentation

Full documentation, tutorial and API reference (C++ and MATLAB):
**<https://ebertolazzi.github.io/Astro>**

## Build

Requires **CMake ≥ 3.28** and a **C++20** compiler (Clang, GCC or MSVC).
The dependencies (GenericContainer, UtilsLite) are taken from sibling
checkouts (`../GC`, `../UtilsLite`, ...) or downloaded by `FetchContent`.

```bash
cmake -S . -B build              # configure (Release by default)
cmake --build build              # build
ctest --test-dir build           # run the tests
cmake --install build            # install in ./lib (or --prefix /path)
```

or, with `rake`:

| Task               | What it does                                          |
|--------------------|-------------------------------------------------------|
| `rake build`       | configure, build and install the library in `lib/`    |
| `rake test`        | build and run the tests in `src_tests/`               |
| `rake doc`         | build the documentation in `doc_generate/build/html`  |
| `rake doc_install` | build the documentation and copy it into `docs/`      |
| `rake clean`       | remove build, `lib`, `lib3rd`, `bin`                  |

Main CMake options:

| Option                      | Default | Meaning                                      |
|-----------------------------|---------|----------------------------------------------|
| `BUILD_SHARED_LIBS`         | `OFF`   | build a shared library                       |
| `BUILD_TESTING`             | top-level | build the test executables                 |
| `ASTRO_BUILD_BENCHMARKS`    | top-level | build the micro-benchmarks                 |
| `ASTRO_INSTALL`             | top-level | generate the install target                |
| `ASTRO_STRICT_WARNINGS`     | `OFF`   | narrowing/conversion warnings                |
| `ASTRO_ALLOW_NETWORK_FETCH` | `ON`    | allow FetchContent to download dependencies  |

### Use from another CMake project

```cmake
include( FetchContent )
FetchContent_Declare(
  Astro
  GIT_REPOSITORY https://github.com/ebertolazzi/Astro.git
  GIT_TAG        master   # pin to a commit or tag for reproducible builds
)
set( BUILD_TESTING OFF )
FetchContent_MakeAvailable( Astro )

target_link_libraries( my_app PRIVATE Astro::Astro )
```

## MATLAB

The folder `toolbox` contains the MATLAB class `Astro` (a MEX wrapper of the
C++ class) and `load_asteroids`. Compile the MEX files with
`CompileAstroLib` (or `CompileAstroLib_cmake`), run `setup`, then:

```matlab
E = Astro();
E.setup_Keplerian( struct( 'name','Earth', 't0',0, 'a',1, 'e',0.0167, ...
                           'i',0, 'Omega',0, 'omega',1.796, 'M0',0, ...
                           'muS', 2.959122082855911e-4 ) );
t = linspace( 0, 365, 400 );
P = E.position( t );
plot3( P(1,:), P(2,:), P(3,:) ); axis equal
```

`toolbox/tests` has complete examples: solar system plots, GTOC asteroid
sets, Lambert/minimum ΔV and Jacobian checks.

## Repository layout

| Path            | Content                                              |
|-----------------|------------------------------------------------------|
| `include/`      | public headers `Astro.hh`, `Astro/*.hxx` (`Units`, `Kepler`, `Dynamics`, `Environment`, `Rocket`) |
| `src/`          | implementation                                       |
| `src_tests/`    | C++ tests (`test_kepler`, `test_conversions`, `test_dynamics`, `test_environment`, `test_astro`, `test_lambert`, `test_generated_derivatives`, ΔV) |
| `toolbox/`      | MATLAB class, MEX sources and tests                  |
| `doc_latex/`    | LaTeX manual of the MATLAB toolbox, algorithm notes  |
| `doc_generate/` | Doxygen + Sphinx sources of the documentation        |
| `docs/`         | published documentation (GitHub Pages)               |

## Author

Enrico Bertolazzi  
Dipartimento di Ingegneria Industriale — Università degli Studi di Trento  
<enrico.bertolazzi@unitn.it> · [homepage](https://e.bertolazzi.dii.unitn.it)

## Credits

The quaternionic orbital elements, the Gauss variational equations
(`include/Astro/Dynamics.hxx`) and the perturbation, ephemeris and
planetary models are ported from the refactored header-only
[Astro](https://github.com/StoccoDavide/Astro) library by
**Davide Stocco** (Copyright (c) 2025 Davide Stocco and Enrico
Bertolazzi, BSD 2-Clause License).

## License

BSD 2-Clause, see [license.txt](license.txt).

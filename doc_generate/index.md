# Astro

```{image} ../icon.png
:alt: Astro
:class: spl-logo dark-light
:align: center
:width: 320px
```

<p class="spl-tagline">
A C++20 library for Keplerian orbits, Lambert problems and minimum
&Delta;V transfers, with a MATLAB interface.
</p>

**Astro** describes a body on a Keplerian orbit around a central attractor
(the Sun by default) in Keplerian or modified equinoctial elements, and
evaluates its position, velocity, acceleration and jerk at any time, the
anomalies (mean, eccentric, hyperbolic, true) and the orbital longitude, the
local frames (RTN, orbital plane) and the gradients and Jacobians of these
quantities with respect to the equinoctial elements. Free functions convert
between element sets and Cartesian states, solve the Kepler equation and the
Lambert problem (multi-revolution), and compute minimum two-impulse
&Delta;V rendezvous. Units are AU and days (`Units.hxx`).

```cpp
#include "Astro.hh"
using namespace AstroLib;

Astro body;
// name, t0 [day], a [AU], e, Omega, omega, i [rad], M0 [rad], mu
body.setup_Keplerian( "Earth", 0, 1.0, 0.0167, 0, 1.796, 0, 0, muSun_UA3DAY2 );

dvec3_t P, V;
body.position_and_velocity( 100, P, V ); // after 100 days: P [AU], V [AU/day]
```

## Explore the documentation

::::{grid} 1 2 3 3
:gutter: 3

:::{grid-item-card} {octicon}`rocket;1.5em;sd-mr-1` Getting started
:link: usage
:link-type: doc

Build and install the library, run the tests, first examples in C++ and
MATLAB.
:::

:::{grid-item-card} {octicon}`mortar-board;1.5em;sd-mr-1` Tutorial
:link: doxygen/html/index
:link-type: doc

A guided tour of the C++ API: element sets, class `Astro`, Lambert and
minimum &Delta;V.
:::

:::{grid-item-card} {octicon}`code;1.5em;sd-mr-1` C++ API reference
:link: index_CPP
:link-type: doc

Every class, method and function of namespace `AstroLib`, generated from
the header comments.
:::

:::{grid-item-card} {octicon}`graph;1.5em;sd-mr-1` MATLAB toolbox
:link: index_MATLAB
:link-type: doc

The MATLAB class `Astro` (MEX wrapper) and the asteroid loader.
:::

:::{grid-item-card} {octicon}`law;1.5em;sd-mr-1` License & author
:link: LICENSE
:link-type: doc

BSD 2-clause license. Written by Enrico Bertolazzi, University of Trento.
:::

::::

## Build in one minute

::::{tab-set}

:::{tab-item} CMake
```bash
cmake -S . -B build              # configure (Release by default)
cmake --build build              # build
ctest --test-dir build           # run the test suite
cmake --install build --prefix /path/to/prefix
```
:::

:::{tab-item} rake
```bash
rake build   # configure, build and install the library
rake run     # build and run the tests
rake doc     # build this documentation
```
:::

:::{tab-item} FetchContent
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
:::

::::

Requires CMake ≥ 3.28 and a C++20 compiler (Clang, GCC or MSVC). The source
code is on [GitHub](https://github.com/ebertolazzi/Astro).

```{toctree}
:hidden:
:maxdepth: 2

Getting started <usage>
C++ API <index_CPP>
MATLAB <index_MATLAB>
Author <author>
License <LICENSE>
```

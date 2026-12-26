# Getting started

`Astro` is a set of C++20 classes and functions for orbital mechanics, with
a MATLAB toolbox.

- [GitHub repository](https://github.com/ebertolazzi/Astro)

## Build and install

Requires **CMake ≥ 3.28** and a **C++20** compiler (Clang, GCC or MSVC).
The dependencies (GenericContainer, UtilsLite) are taken from sibling
checkouts or downloaded by CMake.

::::{tab-set}

:::{tab-item} CMake
```bash
cmake -S . -B build                             # configure (Release by default)
cmake --build build                             # build
ctest --test-dir build                          # run the test suite
cmake --install build --prefix /path/to/prefix  # install
```
:::

:::{tab-item} rake
```bash
rake build   # configure, build and install the library in lib/
rake test    # build and run the tests (src_tests/)
```
:::

::::

## Use from another CMake project

Fetch the library and link the target `Astro::Astro` (its dependencies come
along transitively; set `ASTRO_ALLOW_NETWORK_FETCH=OFF` to use only local
checkouts):

```cmake
include( FetchContent )
FetchContent_Declare(
  Astro
  GIT_REPOSITORY https://github.com/ebertolazzi/Astro.git
  GIT_TAG        master   # pin to a commit or tag for reproducible builds
)
set( BUILD_TESTING OFF )
FetchContent_MakeAvailable( Astro )

add_executable( my_app main.cc )
target_link_libraries( my_app PRIVATE Astro::Astro )
```

## Units

Positions are in AU, times in days, angles in radians. `Units.hxx` provides
the conversion constants (`one_UA_to_km`, `one_DAY_to_second`, ...), the
gravitational parameter of the Sun `muSun_UA3DAY2` and the helpers
`UA_to_km`, `UA_by_DAY_to_km_by_s`, ...

## First example in C++

```cpp
#include "Astro.hh"
using namespace AstroLib;

int main() {
  Astro A, B;
  A.setup_Keplerian( "A", 0, 1.0, 0.01, 0, 0, 0,   0, muSun_UA3DAY2 );
  B.setup_Keplerian( "B", 0, 1.5, 0.09, 0, 0, 0.03, 0, muSun_UA3DAY2 );

  real_type t1 = 0, t2 = 200;           // departure and arrival [day]
  dvec3_t R1, R2, W1, W2, V1, V2;
  A.position_and_velocity( t1, R1, W1 );
  B.position_and_velocity( t2, R2, W2 );

  // Lambert arc from R1 to R2 in t2-t1 days, zero revolutions
  integer ok = Lambert( R1, R2, t2-t1, 0, muSun_UA3DAY2, V1, V2 );
}
```

## First example in MATLAB

Compile the MEX files with `CompileAstroLib` (folder `toolbox`), run
`setup`, then

```matlab
E = Astro();
E.setup_Keplerian( struct( 'name','Earth', 't0',0, 'a',1, 'e',0.0167, ...
                           'i',0, 'Omega',0, 'omega',1.796, 'M0',0, ...
                           'muS', 2.959122082855911e-4 ) );
t = linspace( 0, 365, 400 );
P = E.position( t );
plot3( P(1,:), P(2,:), P(3,:) );
```

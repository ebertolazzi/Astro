# Astro: Getting Started {#mainpage}

**Astro** is a C++20 library for orbital mechanics: bodies on Keplerian
orbits, conversions between element sets and Cartesian states, the Kepler
equation, the Lambert problem and minimum two-impulse transfers. This is the
API reference, generated directly from the header comments.

Everything lives in namespace AstroLib. Include the single header
`Astro.hh`. Lengths are in AU, times in days, angles in radians.

## Element sets

AstroLib::Keplerian holds the classical elements
\f$ (a, e, i, \Omega, \omega) \f$; AstroLib::Equinoctial the modified
equinoctial elements \f$ (p, f, g, h, k) \f$ plus the flag `retrograde`,
with true longitude \f$ L = \theta + \omega + \Omega \f$ as fast variable:

\f[
  p = a(1-e^2),\quad
  f = e\cos(\omega+\Omega),\quad
  g = e\sin(\omega+\Omega),\quad
  h = \tan\tfrac{i}{2}\cos\Omega,\quad
  k = \tan\tfrac{i}{2}\sin\Omega .
\f]

AstroLib::from_Keplerian_to_Equinoctial, AstroLib::from_equinoctial_to_Keplerian,
AstroLib::equinoctial_to_point_and_velocity and
AstroLib::point_and_velocity_to_Equinoctial_and_Keplerian convert between
them and Cartesian states.

## The class Astro

AstroLib::Astro stores both representations, the epoch \f$ t_0 \f$, the
mean anomaly \f$ M_0 \f$ at \f$ t_0 \f$ and the gravitational parameter
\f$ \mu \f$ of the attractor. Set it up with `setup_Keplerian`,
`setup_Equinoctial`, `setup_using_point_and_velocity` or from a
GenericContainer, then evaluate:

- `position_and_velocity`, `position`, `velocity`, `acceleration`, `jerk` at time `t`;
- `mean_anomaly`, `true_anomaly`, `L_orbital` (and its derivatives);
- `local_frame`, `ellipse_frame`, `normal`;
- `period`, `apoapsis`, `periapsis`, `orbit_energy`;
- gradients and Jacobians with respect to \f$ (p,f,g,h,k,L) \f$:
  `position_EQ_jacobian`, `velocity_EQ_jacobian`, `M0_EQ_gradient`, ...

```cpp
#include "Astro.hh"
using namespace AstroLib;

Astro E;
E.setup_Keplerian( "Earth", 0, 1.0, 0.0167, 0, 1.796, 0, 0, muSun_UA3DAY2 );
dvec3_t P, V;
E.position_and_velocity( 30, P, V );
```

## Lambert problem and minimum DeltaV

AstroLib::Lambert computes the velocities `V1`, `V2` of the conic arc from
`R1` to `R2` in a given time of flight with `m` complete revolutions.
AstroLib::minimum_DeltaV finds the transfer that minimises
\f$ |\Delta V_1| + |\Delta V_2| \f$ between two given states, and the
overload with a list of AstroLib::minimum_DeltaV_trip scans departure and
arrival windows.

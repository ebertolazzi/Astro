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

## Perturbed motion: quaternionic elements and Gauss equations

`Astro/Dynamics.hxx` adds the equations of motion of a body orbiting a point
mass \f$ \mu \f$ and subject to a perturbing acceleration
\f$ \mathbf{a}=[a_r,a_t,a_n]^T \f$ (for example thrust over mass) given in the
RTN frame of the current state (AstroLib::point_and_velocity_to_Frenet_RTN).
Each function returns the time derivative of the state in the ordering of the
corresponding element set:

| Elements | State | Equations |
|----------|-------|-----------|
| Cartesian | \f$ (\mathbf{r},\mathbf{v}) \f$ | AstroLib::cartesian_eom |
| Keplerian (mean anomaly) | \f$ (a,e,i,\Omega,\omega,M) \f$ | AstroLib::keplerian_eom (singular for \f$ e=0 \f$, \f$ i=0,\pi \f$) |
| Modified equinoctial | \f$ (p,f,g,h,k,L) \f$ | AstroLib::equinoctial_eom (Gauss variational equations) |
| Quaternionic | \f$ (p,f,g,q_0,q_1,q_2,q_3,\theta) \f$ | AstroLib::quaternionic_eom |

The quaternionic elements AstroLib::Quaternionic describe the orbital plane
with a unit quaternion (scalar first) of the rotation to an *ideal frame*
whose third axis is the angular momentum and which does not twist about it;
\f$ p,f,g,\theta \f$ are the planar equinoctial elements and the true
longitude in that frame. They are nonsingular for any inclination
(retrograde and equatorial orbits included) and \f$ e<1 \f$, and the norm of
the quaternion is conserved. Conversions:
AstroLib::point_and_velocity_to_quaternionic,
AstroLib::quaternionic_to_point_and_velocity,
AstroLib::equinoctial_to_quaternionic, AstroLib::quaternionic_to_equinoctial;
AstroLib::quaternion_to_rotation and AstroLib::rotation_to_quaternion convert
between a unit quaternion and a rotation matrix.

## Environment: J2, drag, Julian dates, Sun, magnetic field

`Astro/Environment.hxx` collects the models that produce the perturbing
acceleration and the data of the surrounding environment:

- AstroLib::Environment: zonal harmonic \f$ J_2 \f$ and drag of an
  exponential atmosphere rotating with the planet.
  `acceleration()` returns the acceleration in the inertial planet-centred
  frame, `acceleration_rtn()` the same in the RTN frame, ready to be used as
  `Trtn` of the equations of motion above. All fields are in a consistent
  length/time unit set (km and s, or UA and day);
- AstroLib::julian_date, AstroLib::modified_julian_date, AstroLib::JD_to_date,
  AstroLib::MJD_to_date: conversion between Gregorian dates and (modified)
  Julian dates; `J2000_JD` and `J2000_MJD` are the J2000.0 epoch;
- AstroLib::SunAnalytic: unit vector towards the Sun (low-precision
  Astronomical Almanac formula) and its time derivative;
- AstroLib::earth_magnetic_field_dipole: centred dipole model of the Earth
  magnetic field (position in km, field in nT);
- planetary constants in `Units.hxx` (`muEarth_km3s2`, `radiusEarth_km`,
  `J2Earth`, `muMoon_km3s2`, ...) and the J2000 elements of the Earth and the
  Moon (AstroLib::earth_keplerian_J2000, AstroLib::moon_keplerian_J2000).

```cpp
#include "Astro.hh"
using namespace AstroLib;

// state of a low Earth orbit (km, s): a, e, i, Omega, omega, true anomaly
Keplerian K{ 7000.0, 0.01, degrees_to_radiants(98.0), 0.3, 1.0 };
dvec3_t P, V;
Keplerian_to_point_and_velocity( K, 0.5, muEarth_km3s2, P, V );

// J2 and drag acceleration in the RTN frame of the state
Environment env;
env.j2            = J2Earth;
env.planet_radius = radiusEarth_km;
env.drag          = 1e-9;          // beta*rho0 [1/km]
env.drag_radius   = 7000.0;        // r0 [km]
env.scale_height  = 60.0;          // H [km]
env.planet_rate   = 7.2921159e-5;  // [1/s]
dvec3_t Trtn = env.acceleration_rtn( P, V, muEarth_km3s2 );

// quaternionic elements and their time derivative
Quaternionic Q;
point_and_velocity_to_quaternionic( P, V, muEarth_km3s2, Q );
real_type dQ[8];                   // d/dt (p,f,g,q0,q1,q2,q3,theta)
quaternionic_eom( Q, Trtn, muEarth_km3s2, dQ );

// Sun direction (GCRF) one hour after 2025-03-20 12h, magnetic field at P
SunAnalytic sun( julian_date(2025,3,20.5) - J2000_JD, 1.0 );  // epoch [day], time unit [s]
dvec3_t s = sun.direction( 3600.0 );
dvec3_t B = earth_magnetic_field_dipole( P );                 // [nT]
```

The quaternionic elements, the Gauss equations and the environment models are
ported from the [Astro](https://github.com/StoccoDavide/Astro) library by
Davide Stocco (see the Credits in the repository README).

/*--------------------------------------------------------------------------*\
 |                                                                          |
 |  Copyright (C) 2007                                                      |
 |                                                                          |
 |         , __                 , __                                        |
 |        /|/  \               /|/  \                                       |
 |         | __/ _   ,_         | __/ _   ,_                                |
 |         |   \|/  /  |  |   | |   \|/  /  |  |   |                        |
 |         |(__/|__/   |_/ \_/|/|(__/|__/   |_/ \_/|/                       |
 |                           /|                   /|                        |
 |                           \|                   \|                        |
 |                                                                          |
 |      Enrico Bertolazzi                                                   |
 |      Dipartimento di Ingegneria Industriale                              |
 |      Università degli Studi di Trento                                    |
 |      email: enrico.bertolazzi@unitn.it                                   |
 |                                                                          |
 |  Orbital environment: J2 and drag perturbations, Julian dates, Sun       |
 |  ephemeris, Earth magnetic dipole, J2000 elements of Earth and Moon.     |
 |  Ported (non-templated, no automatic differentiation) from Astro         |
 |  (https://github.com/StoccoDavide/Astro), Copyright (c) 2025             |
 |  Davide Stocco and Enrico Bertolazzi, BSD 2-Clause License.              |
 |  Original code and tests by Davide Stocco.                               |
 |                                                                          |
\*--------------------------------------------------------------------------*/

// ambiente orbitale: perturbazioni J2 e drag, date giuliane, Sole, campo magnetico terrestre

#pragma once

#ifndef ASTRO_LOCAL_ENVIRONMENT_dot_HH
#define ASTRO_LOCAL_ENVIRONMENT_dot_HH

//! \file Environment.hxx
//! \author Davide Stocco, Enrico Bertolazzi (original Astro code, BSD 2-Clause)

namespace AstroLib {

  /*
  //   ____            _             _           _   _
  //  |  _ \ ___ _ __ | |_ _   _ _ _| |__   __ _| |_(_) ___  _ __  ___
  //  | |_) / _ \ '__|| __| | | | '_| '_ \ / _` | __| |/ _ \| '_ \/ __|
  //  |  __/  __/ |   | |_| |_| | |  | |_) | (_| | |_| | (_) | | | \__ \
  //  |_|   \___|_|    \__|\__,_|_|  |_.__/ \__,_|\__|_|\___/|_| |_|___/
  */

  //!
  //! Perturbations of a low orbit around a planet: the zonal harmonic
  //! \f$ J_2 \f$ and the drag of an exponential atmosphere rotating with the
  //! planet.
  //!
  //! The drag acceleration is
  //! \f$ \mathbf{a}_D=-\tfrac12\beta\rho(r)\|\mathbf{v}_r\|\mathbf{v}_r \f$,
  //! with the velocity relative to the atmosphere
  //! \f$ \mathbf{v}_r=\mathbf{v}-\omega_E\hat{\mathbf{z}}\times\mathbf{r} \f$,
  //! the ballistic coefficient \f$ \beta=C_DA/m \f$ and the density
  //! \f$ \rho(r)=\rho_0e^{-(r-r_0)/H} \f$.  Only the product
  //! \f$ \beta\rho_0 \f$ matters: it is the field #drag.
  //!
  //! \par Units
  //! The structure is unit agnostic: every field must be expressed in a
  //! consistent set of length unit \f$ [L] \f$ and time unit \f$ [T] \f$ (for
  //! example km and s, or UA and day).  With \f$ \mu \f$ in
  //! \f$ [L^3/T^2] \f$ and the state in \f$ [L] \f$, \f$ [L/T] \f$ the
  //! accelerations are in \f$ [L/T^2] \f$.  Fields: #j2 [-], #planet_radius
  //! \f$ [L] \f$, #drag \f$ [1/L] \f$ (\f$ \beta \f$ in \f$ [L^2/\mathrm{kg}] \f$
  //! times \f$ \rho_0 \f$ in \f$ [\mathrm{kg}/L^3] \f$), #drag_radius
  //! \f$ [L] \f$, #scale_height \f$ [L] \f$, #planet_rate \f$ [1/T] \f$.
  //!
  //! \par Frames
  //! The position and velocity are in the *inertial* planet-centred frame whose
  //! \f$ xy \f$ plane is the planet equator (the rotation axis is
  //! \f$ \hat{\mathbf{z}} \f$).  acceleration() returns the acceleration in the
  //! same *inertial* frame; the equations of motion of this library
  //! (cartesian_eom(), keplerian_eom(), equinoctial_eom(), quaternionic_eom())
  //! take the acceleration in the *RTN* frame of the current state, see
  //! acceleration_rtn().
  //!
  //! \note Ported from Astro-main/include/Astro/Constellation.hh
  //!       (Environment::acceleration), non-templated.
  //!
  struct Environment {
    real_type j2{0};               //!< Zonal harmonic \f$ J_2 \f$ (zero to neglect it).
    real_type planet_radius{0};    //!< Equatorial radius of the planet \f$ R \f$ \f$ [L] \f$.
    real_type drag{0};             //!< Drag factor \f$ \beta\rho_0 \f$ \f$ [1/L] \f$ (zero to neglect the drag).
    real_type drag_radius{1};      //!< Radius \f$ r_0 \f$ of the reference density \f$ \rho_0 \f$ \f$ [L] \f$.
    real_type scale_height{1};     //!< Scale height \f$ H \f$ of the atmosphere \f$ [L] \f$.
    real_type planet_rate{0};      //!< Rotation rate \f$ \omega_E \f$ of the planet and its atmosphere \f$ [1/T] \f$.
    bool      j2_mean_inplane{false}; //!< Drop the in-plane short-period terms of \f$ J_2 \f$ (see acceleration()).

    //!
    //! Perturbing acceleration *in the inertial frame* (the planet equator is
    //! the \f$ xy \f$ plane), in \f$ [L/T^2] \f$.
    //!
    //! In the RTN frame
    //! \f$ (\hat{\mathbf{r}},\hat{\mathbf{t}},\hat{\mathbf{h}}) \f$ the
    //! \f$ J_2 \f$ acceleration is
    //! \f$ -\varepsilon\,[1-3\hat{r}_z^2,\ 2\hat{r}_z\hat{t}_z,\ 2\hat{r}_z\hat{h}_z] \f$,
    //! with \f$ \varepsilon=\tfrac32J_2\mu R^2/r^4 \f$.  With #j2_mean_inplane
    //! the in-plane terms that oscillate at twice the orbital frequency on a
    //! circular orbit,
    //! \f$ -\varepsilon\,[\tfrac32(\hat{t}_z^2-\hat{r}_z^2),\ 2\hat{r}_z\hat{t}_z] \f$,
    //! are dropped: to first order in \f$ J_2 \f$ they cause only short-period
    //! oscillations of the radius and of the phase (an along-track oscillation
    //! of amplitude \f$ \tfrac18J_2(R/a)^2\sin^2i \f$ rad), while the secular
    //! drift of the phase and the regression of the node are unchanged.  This
    //! is the planning model of a constellation whose phases are held.  In
    //! this mode the orbit plane is defined by \f$ \mathbf{r}\times\mathbf{v} \f$
    //! (nonzero).
    //!
    //! \param[in] P  Position \f$ \mathbf{r} \f$ \f$ [L] \f$ (inertial).
    //! \param[in] V  Velocity \f$ \mathbf{v} \f$ \f$ [L/T] \f$ (inertial).
    //! \param[in] muS Gravitational parameter \f$ \mu \f$ \f$ [L^3/T^2] \f$.
    //! \return The perturbing acceleration (inertial frame).
    //!
    dvec3_t
    acceleration(
      dvec3_t const & P,
      dvec3_t const & V,
      real_type       muS
    ) const;

    //!
    //! The same perturbing acceleration of acceleration() expressed in the
    //! RTN frame of the state (see point_and_velocity_to_Frenet_RTN), i.e.
    //! the argument `Trtn` of cartesian_eom(), keplerian_eom(),
    //! equinoctial_eom() and quaternionic_eom().  Same units of acceleration().
    //!
    dvec3_t
    acceleration_rtn(
      dvec3_t const & P,
      dvec3_t const & V,
      real_type       muS
    ) const;
  };

  /*
  //       _       _ _
  //      | |_   _| (_) __ _ _ __
  //   _  | | | | | | |/ _` | '_ \
  //  | |_| | |_| | | | (_| | | | |
  //   \___/ \__,_|_|_|\__,_|_| |_|
  */

  //!
  //! Julian date of a Gregorian calendar date (Meeus, *Astronomical
  //! Algorithms*, 2nd ed., Chapter 7).  The day may have a fractional part
  //! (\f$ 1.5 \f$ is noon of the first day, so
  //! `julian_date(2000,1,1.5)` is J2000_JD); for an integer day the result is
  //! the Julian date at 0h.
  //! \note Astro-main takes an integer day; a real day is the only
  //!       (compatible) change.
  //!
  real_type
  julian_date( integer year, integer month, real_type day );

  //! Modified Julian date \f$ {\rm MJD}={\rm JD}-2400000.5 \f$ of a Gregorian calendar date (see julian_date()).
  real_type
  modified_julian_date( integer year, integer month, real_type day );

  //!
  //! Gregorian calendar date of a Julian date (Meeus, Chapter 7).  The
  //! fraction of the day is discarded (`day` is the integer day containing
  //! the instant; JD 2451545.0 is 2000-01-01 12:00).
  //!
  void
  JD_to_date( real_type JD, integer & year, integer & month, integer & day );

  //! Gregorian calendar date of a modified Julian date (see JD_to_date()).
  void
  MJD_to_date( real_type MJD, integer & year, integer & month, integer & day );

  /*
  //   ____
  //  / ___| _   _ _ __
  //  \___ \| | | | '_ \
  //   ___) | |_| | | | |
  //  |____/ \__,_|_| |_|
  */

  //!
  //! Direction of the Sun from the Earth, from the low-precision formula of
  //! the Astronomical Almanac (accurate to about 0.01 degrees between 1950
  //! and 2050).
  //!
  //! With \f$ d \f$ the days from J2000.0 (TT), the mean longitude
  //! \f$ L=280.460^\circ+0.9856474^\circ d \f$, the mean anomaly
  //! \f$ g=357.528^\circ+0.9856003^\circ d \f$, the ecliptic longitude
  //! \f$ \lambda=L+1.915^\circ\sin g+0.020^\circ\sin 2g \f$ and the obliquity
  //! \f$ \varepsilon=23.439^\circ-0.0000004^\circ d \f$, the unit vector in the
  //! equatorial (GCRF) frame is
  //! \f$ \hat{\mathbf{s}}=[\cos\lambda,\ \cos\varepsilon\sin\lambda,\ \sin\varepsilon\sin\lambda]^T \f$.
  //! The time \f$ t \f$ of the problem is converted to days by an epoch and a
  //! time unit: \f$ d=d_0+t\,(\mathrm{time\_unit}/86400) \f$.
  //!
  //! \note Ported from Astro-main/include/Astro/Ephemeris.hh (SunAnalytic),
  //!       non-templated (no automatic differentiation); the time derivative
  //!       is available analytically with rate().
  //!
  class SunAnalytic {
    real_type m_epoch_days; //!< Days from J2000.0 (TT) at the time zero of the problem.
    real_type m_time_unit;  //!< Seconds per time unit of the problem.

  public:
    //!
    //! \param[in] epoch_days Days from J2000.0 (TT) at the time zero of the problem.
    //! \param[in] time_unit  Seconds per time unit of the problem.
    //!
    SunAnalytic( real_type epoch_days, real_type time_unit )
    : m_epoch_days(epoch_days), m_time_unit(time_unit) {}

    //! Days from J2000.0 at the time zero.
    real_type epoch_days() const { return m_epoch_days; }

    //! Seconds per time unit of the problem.
    real_type time_unit() const { return m_time_unit; }

    //! Unit vector \f$ \hat{\mathbf{s}}(t) \f$ towards the Sun (GCRF) at the time \f$ t \f$ of the problem.
    dvec3_t direction( real_type t ) const;

    //! Time derivative \f$ \dot{\hat{\mathbf{s}}}(t) \f$ (per time unit of the problem).
    dvec3_t rate( real_type t ) const;
  };

  /*
  //   __  __                  _   _
  //  |  \/  | __ _  __ _ _ __ | | | | ___ _ __ ___
  //  | |\/| |/ _` |/ _` | '_ \| |_| |/ _ \ '__/ _ \
  //  | |  | | (_| | (_| | | | |  _  |  __/ | |  __/
  //  |_|  |_|\__,_|\__, |_| |_|_| |_|\___|_|  \___|
  //                |___/
  */

  //! Magnetic dipole moment of the Earth \f$ [\mathrm{T\,m^3}] \f$.
  constexpr real_type const EarthMagneticMoment_Tm3{7.96E15};

  //!
  //! Magnetic field of the Earth modelled as a centred dipole aligned with
  //! the \f$ z \f$ axis (the tilt of about \f$ 9.6^\circ \f$ is neglected):
  //! \f$ \mathbf{B}=\left(3\hat{\mathbf{r}}(\mathbf{m}\cdot\hat{\mathbf{r}})-\mathbf{m}\right)/r^3 \f$,
  //! \f$ \mathbf{m}=[0,0,7.96\times10^{15}]^T\,\mathrm{T\,m^3} \f$.
  //!
  //! \param[in] position Position in the Earth-centred frame **in km**.
  //! \return The field **in nT** (with \f$ r \f$ in km the \f$ \mathrm{T\,m^3} \f$
  //!         moment gives nT because \f$ 1\,\mathrm{km^3}=10^{9}\,\mathrm{m^3} \f$
  //!         and \f$ 1\,\mathrm{T}=10^{9}\,\mathrm{nT} \f$); zero if
  //!         \f$ r<10^{-8} \f$ km.
  //!
  dvec3_t
  earth_magnetic_field_dipole( dvec3_t const & position );

  /*
  //   _____          _   _        __  __
  //  | ____|__ _ _ __| |_| |__    |  \/  | ___   ___  _ __
  //  |  _| / _` | '__| __| '_ \   | |\/| |/ _ \ / _ \| '_ \
  //  | |__| (_| | |  | |_| | | |  | |  | | (_) | (_) | | | |
  //  |_____\__,_|_|   \__|_| |_|  |_|  |_|\___/ \___/|_| |_|
  */

  //!
  //! J2000 Keplerian elements of the Earth--Moon barycenter around the Sun
  //! (`a` in UA, angles in rad), mean ecliptic and equinox of J2000, from
  //! E. M. Standish, JPL "Keplerian Elements for Approximate Positions of the
  //! Major Planets" (J2000 table): \f$ a=1.00000011 \f$ UA,
  //! \f$ e=0.01671022 \f$, \f$ i=0.00005^\circ \f$,
  //! \f$ \Omega=-11.26064^\circ \f$, longitude of perihelion
  //! \f$ \varpi=102.94719^\circ \f$, mean longitude \f$ L=100.46435^\circ \f$.
  //! The argument of periapsis is \f$ \omega=\varpi-\Omega=114.20783^\circ \f$
  //! and the mean anomaly at J2000 is
  //! \f$ M_0=L-\varpi=-2.48284^\circ \equiv 357.51716^\circ \f$
  //! (Earth_M0_J2000_deg).
  //! \note Astro-main/Planets.hh stored \f$ \varpi \f$ (from a different
  //!       table) as \f$ \omega \f$ and \f$ L \f$ as \f$ M_0 \f$;
  //!       corrected here.
  //!
  Keplerian earth_keplerian_J2000();

  constexpr real_type const Earth_M0_J2000_deg{357.51716};  //!< Mean anomaly of the Earth at J2000 [deg], \f$ L-\varpi \f$ (see earth_keplerian_J2000()).

  //!
  //! J2000 Keplerian elements of the Moon around the Earth (`a` in UA, angles
  //! in rad): \f$ a=0.002569555 \f$ UA, \f$ e=0.0549006 \f$,
  //! \f$ i=5.145396^\circ \f$, \f$ \Omega=125.1228^\circ \f$,
  //! \f$ \omega=318.0634^\circ \f$ (values of Astro-main/Planets.hh).
  //! The mean anomaly of Astro-main is Moon_M0_J2000_deg.
  //!
  Keplerian moon_keplerian_J2000();

  constexpr real_type const Moon_M0_J2000_deg{134.96340251}; //!< Mean anomaly of the Moon at J2000 [deg], value of Astro-main/Planets.hh.

}

#endif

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
\*--------------------------------------------------------------------------*/

// raccolta funzioni per il calcolo di traiettorie Kepleriane

#pragma once

#ifndef ASTRO_LOCAL_UNITS_dot_HH
#define ASTRO_LOCAL_UNITS_dot_HH

#ifndef ASTRO_dot_HH
  #include "Astro.hh"
#endif

namespace AstroLib {


  /*
  //    ____                              _
  //   / ___|___  _ ____   _____ _ __ ___(_) ___  _ __
  //  | |   / _ \| '_ \ \ / / _ \ '__/ __| |/ _ \| '_ \
  //  | |__| (_) | | | \ V /  __/ |  \__ \ | (_) | | | |
  //   \____\___/|_| |_|\_/ \___|_|  |___/_|\___/|_| |_|
  */

  //!
  //! \name Unit conversion factors
  //! The library is unit agnostic; the heliocentric unit system used by the
  //! examples and tests has length in astronomical units (UA, as written in
  //! the identifiers), time in days (DAY) and masses in kg.
  //! @{

  constexpr real_type const one_UA_to_km{1.49597870691E8}; //!< One astronomical unit in km [km/UA]
  constexpr real_type const one_DAY_to_second{86400.0};    //!< One day in seconds [s/day]

  constexpr real_type const one_km_to_UA{1/one_UA_to_km};  //!< One km in UA [UA/km]
  constexpr real_type const one_m_to_UA{one_km_to_UA/1000};//!< One m in UA [UA/m]
  constexpr real_type const one_second_to_DAY{1/one_DAY_to_second}; //!< One second in days [day/s]

  //! Conversion of a force per unit mass (or acceleration) from \f$ \mathrm{m/s}^2 \f$ to \f$ \mathrm{UA/day}^2 \f$,
  //! i.e. of a force from \f$ \mathrm{kg\,m/s}^2 \f$ (Newton) to \f$ \mathrm{kg\,UA/day}^2 \f$.
  constexpr real_type const oneNewton_to_kg_UA_DAY2{one_m_to_UA/(one_second_to_DAY*one_second_to_DAY)}; // Kg * m/s^2 => Kg * UA / day^2

  constexpr real_type const gravity_kg_m_s2{9.80665}; //!< Standard gravity \f$ g_0 \f$ [m/s^2]
  //! Standard gravity \f$ g_0 \f$ in \f$ \mathrm{UA/day}^2 \f$ (\f$ g_0 \f$ times oneNewton_to_kg_UA_DAY2).
  constexpr real_type const gravity_kg_UA_DAY2{gravity_kg_m_s2*oneNewton_to_kg_UA_DAY2};

  // costanti gravitazionali

  constexpr real_type const muSun_km3s2{1.32712440018E11}; //!< Gravitational parameter of the Sun [km^3/s^2]
  //! Gravitational parameter of the Sun [UA^3/day^2]
  constexpr real_type const muSun_UA3DAY2{muSun_km3s2*(one_km_to_UA*one_km_to_UA*one_km_to_UA)/(one_second_to_DAY*one_second_to_DAY)};
  //! @}

  //!
  //! Conversion factor of a gravitational parameter from
  //! \f$ \mathrm{km}^3/\mathrm{s}^2 \f$ to \f$ \mathrm{UA}^3/\mathrm{day}^2 \f$.
  //!
  constexpr real_type const km3s2_to_UA3DAY2{(one_km_to_UA*one_km_to_UA*one_km_to_UA)/(one_second_to_DAY*one_second_to_DAY)};

  //! Conversion factor from \f$ \mathrm{UA}^3/\mathrm{day}^2 \f$ to \f$ \mathrm{km}^3/\mathrm{s}^2 \f$.
  constexpr real_type const UA3DAY2_to_km3s2{1/km3s2_to_UA3DAY2};

  //! Conversion factor from \f$ \mathrm{km}^3/\mathrm{s}^2 \f$ to \f$ \mathrm{km}^3/\mathrm{day}^2 \f$.
  constexpr real_type const km3s2_to_km3DAY2{one_DAY_to_second*one_DAY_to_second};

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
  // physical constants of Sun, Earth and Moon
  //
  // Ported from Astro-main/include/Astro/Planets.hh of Astro
  // (https://github.com/StoccoDavide/Astro), Copyright (c) 2025 Davide Stocco
  // and Enrico Bertolazzi, BSD 2-Clause License.  The conversions use the UA
  // of this file (one_UA_to_km).
  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  constexpr real_type const massSun_kg{1.9885E30};                                   //!< Mass of the Sun [kg]
  constexpr real_type const radiusSun_km{695700.0};                                  //!< Radius of the Sun [km]
  constexpr real_type const radiusSun_UA{radiusSun_km*one_km_to_UA};                 //!< Radius of the Sun [UA]

  constexpr real_type const massEarth_kg{5.97219E24};                                //!< Mass of the Earth [kg]
  constexpr real_type const radiusEarth_km{6378.1370};                               //!< Equatorial radius of the Earth [km]
  constexpr real_type const radiusEarth_UA{radiusEarth_km*one_km_to_UA};             //!< Equatorial radius of the Earth [UA]
  constexpr real_type const muEarth_km3s2{398600.4418};                              //!< Gravitational parameter of the Earth [km^3/s^2]
  constexpr real_type const muEarth_km3DAY2{muEarth_km3s2*km3s2_to_km3DAY2};         //!< Gravitational parameter of the Earth [km^3/day^2]
  constexpr real_type const muEarth_UA3DAY2{muEarth_km3s2*km3s2_to_UA3DAY2};         //!< Gravitational parameter of the Earth [UA^3/day^2]
  //!
  //! Second zonal harmonic \f$ J_2 \f$ of the Earth gravity field (EGM2008,
  //! \f$ J_2=1.08262668\times10^{-3} \f$, the value used in the Astro examples;
  //! it is not tabulated in Astro-main/Planets.hh).
  //!
  constexpr real_type const J2Earth{1.08262668E-3};

  constexpr real_type const massMoon_kg{7.34767309E22};                              //!< Mass of the Moon [kg]
  constexpr real_type const radiusMoon_km{1737.400};                                 //!< Radius of the Moon [km]
  constexpr real_type const radiusMoon_UA{radiusMoon_km*one_km_to_UA};               //!< Radius of the Moon [UA]
  constexpr real_type const muMoon_m3s2{4.9048695E12};                               //!< Gravitational parameter of the Moon [m^3/s^2]
  constexpr real_type const muMoon_km3s2{muMoon_m3s2/1.0E9};                         //!< Gravitational parameter of the Moon [km^3/s^2]
  constexpr real_type const muMoon_UA3DAY2{muMoon_km3s2*km3s2_to_UA3DAY2};           //!< Gravitational parameter of the Moon [UA^3/day^2]

  constexpr real_type const J2000_JD {2451545.0};  //!< Julian date of the epoch J2000.0 (2000-01-01 12:00 TT)
  constexpr real_type const J2000_MJD{51544.5};    //!< Modified Julian date of the epoch J2000.0 (= J2000_JD - 2400000.5)

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  //! Convert a length from UA to km.
  //! \param[in] pos length [UA]
  //! \return length [km]
  inline
  real_type
  UA_to_km( real_type pos )
  { return pos * one_UA_to_km; }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  //! Convert a velocity from UA/day to km/s.
  //! \param[in] vel velocity [UA/day]
  //! \return velocity [km/s]
  inline
  real_type
  UA_by_DAY_to_km_by_s( real_type vel )
  { return vel * (one_UA_to_km/one_DAY_to_second); }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  //! Convert an acceleration from UA/day^2 to km/s^2.
  //! \param[in] vel acceleration [UA/day^2] (parameter name `vel` kept from the source)
  //! \return acceleration [km/s^2]
  inline
  real_type
  UA_by_DAY2_to_km_by_s2( real_type vel )
  { return vel * (one_UA_to_km/(one_DAY_to_second*one_DAY_to_second)); }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  //! Convert a jerk (time derivative of the acceleration) from UA/day^3 to km/s^3.
  //! \param[in] vel jerk [UA/day^3] (parameter name `vel` kept from the source)
  //! \return jerk [km/s^3]
  inline
  real_type
  UA_by_DAY3_to_km_by_s3( real_type vel )
  { return vel * (one_UA_to_km/(one_DAY_to_second*one_DAY_to_second*one_DAY_to_second)); }

}

#endif

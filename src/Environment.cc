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

//
// Orbital environment: J2 and drag perturbations, Julian dates, Sun
// ephemeris, Earth magnetic dipole, J2000 elements of Earth and Moon.
// Ported (non-templated, no automatic differentiation) from Astro
// (https://github.com/StoccoDavide/Astro), Copyright (c) 2025
// Davide Stocco and Enrico Bertolazzi, BSD 2-Clause License.
// Original code by Davide Stocco.
//

#include "Astro.hh"

#ifdef __clang__
#pragma clang diagnostic ignored "-Wglobal-constructors"
#endif

namespace AstroLib {

  using std::sqrt;
  using std::exp;
  using std::sin;
  using std::cos;
  using std::floor;

  /*
  //   _____            _                                      _
  //  | ____|_ ____   _(_)_ __ ___  _ __  _ __ ___   ___ _ __ | |_
  //  |  _| | '_ \ \ / / | '__/ _ \| '_ \| '_ ` _ \ / _ \ '_ \| __|
  //  | |___| | | \ V /| | | | (_) | | | | | | | | |  __/ | | | |_
  //  |_____|_| |_|\_/ |_|_|  \___/|_| |_|_| |_| |_|\___|_| |_|\__|
  */

  dvec3_t
  Environment::acceleration(
    dvec3_t const & P,
    dvec3_t const & V,
    real_type       muS
  ) const {
    real_type const r2    { P.squaredNorm() };
    real_type const r_norm{ sqrt(r2) };
    real_type const z2    { P.coeff(2)*P.coeff(2)/r2 };
    dvec3_t a{ dvec3_t::Zero() };
    if ( j2 != 0 && !j2_mean_inplane ) {
      real_type const k{ -1.5*j2*muS*planet_radius*planet_radius/(r2*r2*r_norm) };
      a.coeffRef(0) += k*P.coeff(0)*(1.0 - 5.0*z2);
      a.coeffRef(1) += k*P.coeff(1)*(1.0 - 5.0*z2);
      a.coeffRef(2) += k*P.coeff(2)*(3.0 - 5.0*z2);
    } else if ( j2 != 0 ) {
      real_type const eps{ 1.5*j2*muS*planet_radius*planet_radius/(r2*r2) };
      dvec3_t const r_hat{ P/r_norm };
      dvec3_t const h    { P.cross(V) };
      dvec3_t const h_hat{ h/h.norm() };
      dvec3_t const t_hat{ h_hat.cross(r_hat) };
      real_type const rz{ r_hat.coeff(2) }, tz{ t_hat.coeff(2) }, hz{ h_hat.coeff(2) };
      a -= eps*( (1.0 - 1.5*(rz*rz + tz*tz))*r_hat + 2.0*rz*hz*h_hat );
    }
    if ( drag != 0 ) {
      dvec3_t v_r{ V };
      v_r.coeffRef(0) += planet_rate*P.coeff(1);
      v_r.coeffRef(1) -= planet_rate*P.coeff(0);
      real_type const rho{ exp(-(r_norm - drag_radius)/scale_height) };
      a -= 0.5*drag*rho*v_r.norm()*v_r;
    }
    return a;
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  dvec3_t
  Environment::acceleration_rtn(
    dvec3_t const & P,
    dvec3_t const & V,
    real_type       muS
  ) const {
    dvec3_t Trtn;
    point_and_velocity_Txyz_to_Trtn( P, V, acceleration( P, V, muS ), Trtn );
    return Trtn;
  }

  /*
  //       _       _ _
  //      | |_   _| (_) __ _ _ __
  //   _  | | | | | | |/ _` | '_ \
  //  | |_| | |_| | | | (_| | | | |
  //   \___/ \__,_|_|_|\__,_|_| |_|
  */

  real_type
  julian_date( integer year, integer month, real_type day ) {
    if ( month <= 2 ) {
      year  -= 1;
      month += 12;
    }
    integer const A{ year/100 };
    integer const B{ 2 - A + A/4 };
    return floor(365.25*(year + 4716)) + floor(30.6001*(month + 1)) + day + B - 1524.5;
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  real_type
  modified_julian_date( integer year, integer month, real_type day ) {
    return julian_date( year, month, day ) - 2400000.5;
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  void
  JD_to_date( real_type JD, integer & year, integer & month, integer & day ) {
    integer   const Z{ static_cast<integer>(floor(JD + 0.5)) };
    real_type const F{ (JD + 0.5) - Z };
    integer A{ Z };
    if ( Z >= 2299161 ) {
      integer const alpha{ static_cast<integer>((Z - 1867216.25)/36524.25) };
      A = Z + 1 + alpha - alpha/4;
    }
    integer const B{ A + 1524 };
    integer const C{ static_cast<integer>((B - 122.1)/365.25) };
    integer const D{ static_cast<integer>(365.25*C) };
    integer const E{ static_cast<integer>((B - D)/30.6001) };
    day   = static_cast<integer>(B - D - floor(30.6001*E) + F);
    month = E < 14 ? E - 1 : E - 13;
    year  = month > 2 ? C - 4716 : C - 4715;
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  void
  MJD_to_date( real_type MJD, integer & year, integer & month, integer & day ) {
    JD_to_date( MJD + 2400000.5, year, month, day );
  }

  /*
  //   ____
  //  / ___| _   _ _ __
  //  \___ \| | | | '_ \
  //   ___) | |_| | | | |
  //  |____/ \__,_|_| |_|
  */

  dvec3_t
  SunAnalytic::direction( real_type t ) const {
    constexpr real_type DEG{ std::numbers::pi_v<real_type>/180.0 };
    real_type const d     { m_epoch_days + t*(m_time_unit/86400.0) };
    real_type const g     { (357.528 + 0.9856003*d)*DEG };
    real_type const lambda{ (280.460 + 0.9856474*d)*DEG + 1.915*DEG*sin(g) + 0.020*DEG*sin(2.0*g) };
    real_type const eps   { (23.439 - 0.0000004*d)*DEG };
    dvec3_t s;
    s << cos(lambda), cos(eps)*sin(lambda), sin(eps)*sin(lambda);
    return s;
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  dvec3_t
  SunAnalytic::rate( real_type t ) const {
    constexpr real_type DEG{ std::numbers::pi_v<real_type>/180.0 };
    real_type const day   { m_time_unit/86400.0 };
    real_type const d     { m_epoch_days + t*day };
    real_type const g     { (357.528 + 0.9856003*d)*DEG };
    real_type const lambda{ (280.460 + 0.9856474*d)*DEG + 1.915*DEG*sin(g) + 0.020*DEG*sin(2.0*g) };
    real_type const eps   { (23.439 - 0.0000004*d)*DEG };
    real_type const lambda_dot{ (0.9856474 + (1.915*cos(g) + 0.040*cos(2.0*g))*0.9856003*DEG)*DEG*day };
    real_type const eps_dot   { -0.0000004*DEG*day };
    dvec3_t s_dot;
    s_dot << -sin(lambda)*lambda_dot,
              cos(eps)*cos(lambda)*lambda_dot - sin(eps)*sin(lambda)*eps_dot,
              sin(eps)*cos(lambda)*lambda_dot + cos(eps)*sin(lambda)*eps_dot;
    return s_dot;
  }

  /*
  //   __  __                  _   _
  //  |  \/  | __ _  __ _ _ __ | | | | ___ _ __ ___
  //  | |\/| |/ _` |/ _` | '_ \| |_| |/ _ \ '__/ _ \
  //  | |  | | (_| | (_| | | | |  _  |  __/ | |  __/
  //  |_|  |_|\__,_|\__, |_| |_|_| |_|\___|_|  \___|
  //                |___/
  */

  dvec3_t
  earth_magnetic_field_dipole( dvec3_t const & position ) {
    real_type const r{ position.norm() };
    if ( r < 1e-8 ) return dvec3_t::Zero(); // avoid division by zero
    dvec3_t const r_hat{ position/r };
    dvec3_t m; m << 0, 0, EarthMagneticMoment_Tm3;
    return ( 3.0*r_hat*m.dot(r_hat) - m )/(r*r*r);
  }

  /*
  //   _____          _   _        __  __
  //  | ____|__ _ _ __| |_| |__    |  \/  | ___   ___  _ __
  //  |  _| / _` | '__| __| '_ \   | |\/| |/ _ \ / _ \| '_ \
  //  | |__| (_| | |  | |_| | | |  | |  | | (_) | (_) | | | |
  //  |_____\__,_|_|   \__|_| |_|  |_|  |_|\___/ \___/|_| |_|
  */

  Keplerian
  earth_keplerian_J2000() {
    return Keplerian{
      1.00000011,                       // a [UA]
      0.01671022,                       // e
      degrees_to_radiants(0.00005),     // i
      degrees_to_radiants(-11.26064),   // Omega
      degrees_to_radiants(114.20783)    // omega = varpi - Omega = 102.94719 + 11.26064
    };
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  Keplerian
  moon_keplerian_J2000() {
    return Keplerian{
      0.002569555,                      // a [UA]
      0.0549006,                        // e
      degrees_to_radiants(5.145396),    // i
      degrees_to_radiants(125.1228),    // Omega
      degrees_to_radiants(318.0634)     // omega
    };
  }

}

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

#ifndef ASTRO_LOCAL_KEPLER_DOT_HH
#define ASTRO_LOCAL_KEPLER_DOT_HH

namespace AstroLib {

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  struct Equinoctial {
    real_type p;
    real_type f;
    real_type g;
    real_type h;
    real_type k;
    bool      retrograde;
    void
    info( std::ostream & stream ) const {
      fmt::print( stream,
        "p = {}\n"
        "f = {}\n"
        "g = {}\n"
        "h = {}\n"
        "k = {}\n"
        "{}\n",
        p, f, g, h, k, (retrograde?"RETROGRADE":"NORMAL")\
      );
    }

    //!
    //! Check that the equinoctial elements are valid: all finite, \f$ p>0 \f$
    //! and \f$ f^2+g^2<1 \f$ (elliptic orbits).
    //! \note Sanity checks ported from Astro-main/OrbitalElements.hh (Davide Stocco and Enrico Bertolazzi, BSD 2-Clause).
    //!
    bool
    sanity_check() const {
      return std::isfinite(p) && p > 0 &&
             std::isfinite(f) && std::isfinite(g) && f*f+g*g < 1 &&
             std::isfinite(h) && std::isfinite(k);
    }

    //!
    //! The representation is singular for the inclination for which
    //! \f$ h,k \f$ diverge: \f$ i=\pi \f$ for the prograde representation
    //! (`retrograde == false`), \f$ i=0 \f$ for the retrograde one.
    //! \param[in] tol_i Tolerance on the distance (rad) of \f$ i \f$ (see
    //!                  equinoctial_to_invariant_I) from the singular value.
    //! \return True if the elements are within `tol_i` of the singularity.
    //! \note Generalizes Astro-main Equinoctial::is_singular (prograde only).
    //!
    bool is_singular( real_type tol_i = 1e-8 ) const;

    //! Negation of is_singular().
    bool is_nonsingular( real_type tol_i = 1e-8 ) const { return !is_singular(tol_i); }
  };

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  typedef struct Equinoctial Equinoctial;

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  struct Keplerian {
    real_type a;
    real_type e;
    real_type i;
    real_type Omega;
    real_type omega;

    void
    info( std::ostream & stream ) const {
      fmt::print( stream,
        "a     = {}\n"
        "e     = {}\n"
        "i     = {:<10} [rad]   {} [deg]\n"
        "Omega = {:<10} [rad]   {} [deg]\n"
        "omega = {:<10} [rad]   {} [deg]\n",
        a, e,
        i, radiants_to_degrees(i),
        Omega, radiants_to_degrees(Omega),
        omega, radiants_to_degrees(omega)
      );
    }

    //!
    //! Check that the Keplerian elements are valid: all finite and, for
    //! elliptic orbits (default), \f$ a>0 \f$ and \f$ 0\le e<1 \f$.  With
    //! `allow_hyperbolic` also the hyperbolic orbits \f$ a<0 \f$,
    //! \f$ e>1 \f$ (the convention of this library) are valid.  Singular
    //! orbits (circular, equatorial) are valid.
    //! \note Ported from Astro-main/OrbitalElements.hh (Davide Stocco and Enrico Bertolazzi, BSD 2-Clause), elliptic case.
    //!
    bool
    sanity_check( bool allow_hyperbolic = false ) const {
      if ( !std::isfinite(a) || !std::isfinite(e) ) return false;
      bool ok{ a > 0 && e >= 0 && e < 1 };
      if ( !ok && allow_hyperbolic ) ok = a < 0 && e > 1;
      return ok && std::isfinite(i) && std::isfinite(Omega) && std::isfinite(omega);
    }

    //!
    //! Singular orbit: equatorial (\f$ |\sin i|<\varepsilon_i \f$), circular
    //! (\f$ e<\varepsilon_e \f$) or parabolic (\f$ |e-1|<\varepsilon_e \f$);
    //! in these cases \f$ \Omega \f$, \f$ \omega \f$ (or the Keplerian
    //! Gauss equations) are not defined.
    //!
    bool
    is_singular( real_type tol_i = 1e-8, real_type tol_e = 1e-8 ) const {
      return std::abs(std::sin(i)) < tol_i || std::abs(e) < tol_e || std::abs(e-1) < tol_e;
    }

    //! Negation of is_singular().
    bool
    is_nonsingular( real_type tol_i = 1e-8, real_type tol_e = 1e-8 ) const {
      return !is_singular( tol_i, tol_e );
    }
  };

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  typedef struct Keplerian Keplerian;

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  /*
  //   _                      _             _
  //  (_)_ ____   ____ _ _ __(_) __ _ _ __ | |_ ___
  //  | | '_ \ \ / / _` | '__| |/ _` | '_ \| __/ __|
  //  | | | | \ V / (_| | |  | | (_| | | | | |_\__ \
  //  |_|_| |_|\_/ \__,_|_|  |_|\__,_|_| |_|\__|___/
  */

  //!
  //! Eccentricity vector \f$ \mathbf{e}=\mathbf{v}\times(\mathbf{r}\times\mathbf{v})/\mu-\mathbf{r}/r \f$
  //! (dimensionless, pointing to the periapsis) of a Cartesian state.
  //! It is \f$ \mathbf{A}/\mu \f$ with \f$ \mathbf{A} \f$ the vector of
  //! equinoctial_to_invariant_Avec.
  //! \note Ported from Astro-main/Conversions.hh (Davide Stocco and Enrico Bertolazzi, BSD 2-Clause).
  //!
  dvec3_t
  eccentricity_vector(
    dvec3_t const & P,
    dvec3_t const & V,
    real_type       muS
  );

  real_type equinoctial_to_invariant_A( Equinoctial const & EQ );
  real_type equinoctial_to_invariant_E( Equinoctial const & EQ );
  real_type equinoctial_to_invariant_I( Equinoctial const & EQ );
  real_type equinoctial_to_invariant_lowercase_omega( Equinoctial const & EQ );
  real_type equinoctial_to_invariant_uppercase_Omega( Equinoctial const & EQ );

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  void
  equinoctial_to_invariant_Lvec(
    Equinoctial const & EQ,
    real_type           muS,
    real_type           L[3]
  );

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  void
  equinoctial_to_invariant_Avec(
    Equinoctial const & EQ,
    real_type           muS,
    real_type           A[3]
  );

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  real_type
  equinoctial_to_orbit_energy(
    Equinoctial const & EQ,
    real_type           muS
  );

  //!
  //! Inverse of equinoctial_to_invariant_Lvec/Avec: from the angular momentum
  //! vector L and the Laplace-Runge-Lenz vector A (= mu * eccentricity vector)
  //! compute p,f,g,h,k in the prograde or retrograde representation.
  //!
  void
  invariant_to_equinoctial(
    real_type const L[3],
    real_type const A[3],
    real_type       muS,
    bool            retrograde,
    Equinoctial &   EQ
  );

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  static
  inline
  real_type
  equinoctial_to_apoapsis( Equinoctial const & EQ ) {
    real_type e = hypot(EQ.f,EQ.g);
    return EQ.p/(1-e);
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  static
  inline
  real_type
  equinoctial_to_periapsis( Equinoctial const & EQ ) {
    real_type e = hypot(EQ.f,EQ.g);
    return EQ.p/(1+e);
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  real_type equinoctial_to_x( Equinoctial const & EQ, real_type L );
  real_type equinoctial_to_y( Equinoctial const & EQ, real_type L );
  real_type equinoctial_to_z( Equinoctial const & EQ, real_type L );
  real_type equinoctial_to_vx( Equinoctial const & EQ, real_type L, real_type muS );
  real_type equinoctial_to_vy( Equinoctial const & EQ, real_type L, real_type muS );
  real_type equinoctial_to_vz( Equinoctial const & EQ, real_type L, real_type muS );

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  real_type equinoctial_to_radius( Equinoctial const & EQ, real_type L );
  real_type equinoctial_to_velocity( Equinoctial const & EQ, real_type L, real_type muS );

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  real_type mean_anomaly_to_E( real_type M, real_type e );
  real_type mean_anomaly_to_H( real_type M, real_type e );

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  real_type eccentric_anomaly_to_true_anomaly( real_type E, real_type e );
  real_type E_to_true_anomaly( real_type E, real_type e );
  real_type H_to_true_anomaly( real_type H, real_type e );
  real_type true_anomaly_to_mean_anomaly( real_type theta, real_type e );

  //! elliptic: continuous in theta, keeps the revolutions
  real_type true_anomaly_to_eccentric_anomaly( real_type theta, real_type e );
  //! \f$ M = E - e\sin E \f$
  real_type eccentric_anomaly_to_mean_anomaly( real_type E, real_type e );
  //! hyperbolic: valid below the asymptote \f$ |\theta|<\arccos(-1/e) \f$
  real_type true_anomaly_to_H( real_type theta, real_type e );
  //! \f$ M = e\sinh H - H \f$
  real_type H_to_mean_anomaly( real_type H, real_type e );
  //! elliptic or hyperbolic (solve Kepler equation)
  real_type mean_anomaly_to_true_anomaly( real_type M, real_type e );

  //! mean longitude \f$ \lambda = M + \varpi \f$ from true longitude \f$ L = \theta + \varpi \f$
  real_type true_longitude_to_mean_longitude( Equinoctial const & EQ, real_type L );
  //! true longitude \f$ L \f$ from mean longitude \f$ \lambda \f$
  real_type mean_longitude_to_true_longitude( Equinoctial const & EQ, real_type lambda );

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  void
  from_Keplerian_to_Equinoctial(
    Keplerian const & K,
    Equinoctial &     EQ
  );

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  void
  from_Keplerian_to_Equinoctial(
    Keplerian const & K,  real_type   theta,
    Equinoctial &     EQ, real_type & L
  );

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  void
  from_equinoctial_to_Keplerian(
    Equinoctial const & EQ,
    Keplerian &         K
  );

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  void
  from_equinoctial_to_Keplerian(
    Equinoctial const & EQ, real_type   L,
    Keplerian & K,          real_type & theta
  );

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  void
  equinoctial_to_reference(
    Equinoctial const & EQ,
    real_type           f[3],
    real_type           g[3],
    real_type           w[3]
  );

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  void
  Keplerian_to_reference(
    Keplerian const & K,
    real_type         X[3],
    real_type         Y[3],
    real_type         Z[3]
  );

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  void
  point_and_velocity_to_Equinoctial_and_Keplerian(
    dvec3_t const & P,
    dvec3_t const & V,
    real_type       muS,
    Equinoctial &   EQ,
    real_type &     L,
    Keplerian &     K,
    real_type &     theta,
    real_type &     M0
  );

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  //! Cartesian state from Keplerian elements and true anomaly
  void
  Keplerian_to_point_and_velocity(
    Keplerian const & K,
    real_type         theta,
    real_type         muS,
    dvec3_t         & P,
    dvec3_t         & V
  );

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  void
  equinoctial_to_point(
    Equinoctial const & EQ,
    real_type           L,
    real_type           P[3]
  );

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  void
  equinoctial_to_velocity(
    Equinoctial const & EQ,
    real_type           L,
    real_type           muS,
    real_type           V[3]
  );

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  void
  equinoctial_to_point_and_velocity(
    Equinoctial const & EQ,
    real_type           L,
    real_type           muS,
    real_type           P[3],
    real_type           V[3]
  );

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  void
  point_and_velocity_to_Frenet_RTN(
    dvec3_t const & P,
    dvec3_t const & V,
    dvec3_t       & Dr,
    dvec3_t       & Dt,
    dvec3_t       & Dn
  );

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  void
  equinoctial_to_Frenet_RTN(
    Equinoctial const & EQ,
    real_type           L,
    dvec3_t           & Dr,
    dvec3_t           & Dt,
    dvec3_t           & Dn
  );

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  //! rotation matrix XYZ -> RTN (rows are the unit vectors r, t, n)
  Eigen::Matrix<real_type,3,3>
  equinoctial_to_RTN_matrix( Equinoctial const & EQ, real_type L );

  /*
  //                   _ _____
  //    _____   ____ _| |_   _|
  //   / _ \ \ / / _` | | | |
  //  |  __/\ V / (_| | | | |
  //   \___| \_/ \__,_|_| |_|
  */

  void
  equinoctial_Trtn_to_Txyz(
    Equinoctial const & EQ,
    real_type           L,
    dvec3_t     const & Trtn,
    dvec3_t           & Txyz
  );

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  void
  point_and_velocity_Trtn_to_Txyz(
    dvec3_t const & P,
    dvec3_t const & V,
    dvec3_t const & Trtn,
    dvec3_t       & Txyz
  );

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  void
  equinoctial_Txyz_to_Trtn(
    Equinoctial const & EQ,
    real_type           L,
    dvec3_t     const & Txyz,
    dvec3_t           & Trtn
  );

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  void
  point_and_velocity_Txyz_to_Trtn(
    dvec3_t const & P,
    dvec3_t const & V,
    dvec3_t const & Txyz,
    dvec3_t       & Trtn
  );

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  // matrice
  real_type // value of b^T
  equinoctial_matrix(
    Equinoctial const & EQ,
    real_type           L,
    real_type           muS,
    real_type           A[6][3]
  );

}

#endif

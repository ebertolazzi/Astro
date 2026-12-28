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

  //!
  //! \struct Equinoctial
  //!
  //! Modified equinoctial orbital elements \f$ (p,f,g,h,k) \f$ (Walker, Ireland, Owens),
  //! free of the singularities of the classical elements for circular and
  //! (almost) equatorial orbits.  The true longitude \f$ L \f$ is not stored
  //! here: it is passed separately to the functions that need it.
  //!
  //! In terms of the Keplerian elements (see Keplerian), with \f$ I=+1 \f$ for
  //! the prograde and \f$ I=-1 \f$ for the retrograde representation:
  //! \f[
  //!   p = a(1-e^2),\quad
  //!   f = e\cos(\omega+I\,\Omega),\quad
  //!   g = e\sin(\omega+I\,\Omega),\quad
  //!   L = \omega+I\,\Omega+\theta
  //! \f]
  //! \f[
  //!   (h,k) = \tan^{I}(i/2)\,(\cos\Omega,\sin\Omega)
  //! \f]
  //! i.e. \f$ h=\tan(i/2)\cos\Omega \f$ (prograde) and
  //! \f$ h=\cot(i/2)\cos\Omega \f$ (retrograde), and similarly for \f$ k \f$.
  //!
  //! \par Retrograde convention
  //! The prograde representation (`retrograde == false`) is singular for
  //! \f$ i=\pi \f$; the retrograde one (`retrograde == true`) is singular for
  //! \f$ i=0 \f$.  The flag selects the representation and must be kept
  //! together with the other fields: it is set by from_Keplerian_to_Equinoctial
  //! (retrograde when \f$ |i|>\pi/2 \f$) and by
  //! point_and_velocity_to_Equinoctial_and_Keplerian (retrograde when the
  //! \f$ z \f$ component of the angular momentum is negative).
  //!
  //! Angles are in radians, \f$ p \f$ in the length unit consistent with the
  //! gravitational parameter \f$ \mu \f$ passed to the conversion functions.
  //!
  struct Equinoctial {
    real_type p;          //!< semi-latus rectum \f$ p=a(1-e^2) \f$ (length)
    real_type f;          //!< \f$ f=e\cos(\omega+I\Omega) \f$ (dimensionless)
    real_type g;          //!< \f$ g=e\sin(\omega+I\Omega) \f$ (dimensionless)
    real_type h;          //!< \f$ h=\tan^{I}(i/2)\cos\Omega \f$ (dimensionless)
    real_type k;          //!< \f$ k=\tan^{I}(i/2)\sin\Omega \f$ (dimensionless)
    bool      retrograde; //!< `true` for the retrograde representation (\f$ I=-1 \f$, singular at \f$ i=0 \f$)

    //! Print the elements and the representation (NORMAL/RETROGRADE tag) on `stream`.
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

  //! Alias of the struct Equinoctial (C-style typedef).
  typedef struct Equinoctial Equinoctial;

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  //!
  //! \struct Keplerian
  //!
  //! Classical Keplerian orbital elements.  Angles are in radians; the
  //! reference frame is the inertial \f$ xyz \f$ frame of the Cartesian state,
  //! the orbit plane being identified by the inclination \f$ i \f$ and the
  //! longitude of the ascending node \f$ \Omega \f$.
  //! The semi-major axis is negative and \f$ e>1 \f$ for hyperbolic orbits.
  //! Conversion to the equinoctial elements (Equinoctial) is done by
  //! from_Keplerian_to_Equinoctial and the reverse by
  //! from_equinoctial_to_Keplerian; the elements are singular for
  //! \f$ e=0 \f$ and \f$ \sin i=0 \f$ (see is_singular()).
  //!
  struct Keplerian {
    real_type a;     //!< semi-major axis (length), \f$ a<0 \f$ for hyperbolic orbits
    real_type e;     //!< eccentricity (dimensionless)
    real_type i;     //!< inclination \f$ i \f$ (rad), \f$ i>\pi/2 \f$ means retrograde orbit
    real_type Omega; //!< longitude of the ascending node \f$ \Omega \f$ (rad)
    real_type omega; //!< argument of the periapsis \f$ \omega \f$ (rad)

    //! Print the elements on `stream` (angles in rad and deg).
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

  //! Alias of the struct Keplerian (C-style typedef).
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

  //! \name Classical elements from the equinoctial ones
  //! Each function returns one classical element of the orbit described by
  //! the equinoctial elements `EQ`, taking into account the retrograde flag.
  //! @{

  //! Semi-major axis \f$ a=p/(1-f^2-g^2) \f$ (negative for hyperbolic orbits).
  real_type equinoctial_to_invariant_A( Equinoctial const & EQ );
  //! Eccentricity \f$ e=\sqrt{f^2+g^2} \f$.
  real_type equinoctial_to_invariant_E( Equinoctial const & EQ );
  //! Inclination \f$ i=2\arctan\sqrt{h^2+k^2} \f$ (prograde) or
  //! \f$ i=\pi-2\arctan\sqrt{h^2+k^2} \f$ (retrograde), in radians reduced to \f$ (-\pi,\pi] \f$.
  real_type equinoctial_to_invariant_I( Equinoctial const & EQ );
  //! Argument of the periapsis \f$ \omega={\rm atan2}(g,f)-\Omega \f$ (prograde)
  //! or \f$ {\rm atan2}(g,f)+\Omega \f$ (retrograde), in radians reduced to \f$ (-\pi,\pi] \f$.
  real_type equinoctial_to_invariant_lowercase_omega( Equinoctial const & EQ );
  //! Longitude of the ascending node \f$ \Omega={\rm atan2}(k,h) \f$ in radians, in \f$ (-\pi,\pi] \f$.
  real_type equinoctial_to_invariant_uppercase_Omega( Equinoctial const & EQ );
  //! @}

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  //!
  //! Angular momentum vector \f$ \mathbf{L}=\mathbf{r}\times\mathbf{v} \f$
  //! (per unit mass) of the orbit in the inertial frame:
  //! \f$ \mathbf{L}=\sqrt{\mu p}\,\hat{w} \f$ with \f$ \hat{w} \f$ the
  //! third vector of equinoctial_to_reference.
  //! \param[in]  EQ  equinoctial elements
  //! \param[in]  muS gravitational parameter \f$ \mu \f$
  //! \param[out] L   the three components of \f$ \mathbf{L} \f$
  //!
  void
  equinoctial_to_invariant_Lvec(
    Equinoctial const & EQ,
    real_type           muS,
    real_type           L[3]
  );

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  //!
  //! Laplace-Runge-Lenz vector \f$ \mathbf{A}=\mu\,\mathbf{e} \f$ of the
  //! orbit, \f$ \mathbf{e}=f\hat{f}+g\hat{g} \f$ (eccentricity vector).
  //! \param[in]  EQ  equinoctial elements
  //! \param[in]  muS gravitational parameter \f$ \mu \f$
  //! \param[out] A   the three components of \f$ \mathbf{A} \f$
  //!
  void
  equinoctial_to_invariant_Avec(
    Equinoctial const & EQ,
    real_type           muS,
    real_type           A[3]
  );

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  //!
  //! Specific orbital energy \f$ \varepsilon=-\mu/(2a)=\mu(f^2+g^2-1)/(2p) \f$.
  //! \param[in] EQ  equinoctial elements
  //! \param[in] muS gravitational parameter \f$ \mu \f$
  //!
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

  //! Apoapsis distance \f$ p/(1-e) \f$, \f$ e=\sqrt{f^2+g^2} \f$ (elliptic orbits).
  static
  inline
  real_type
  equinoctial_to_apoapsis( Equinoctial const & EQ ) {
    real_type e = hypot(EQ.f,EQ.g);
    return EQ.p/(1-e);
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  //! Periapsis distance \f$ p/(1+e) \f$, \f$ e=\sqrt{f^2+g^2} \f$.
  static
  inline
  real_type
  equinoctial_to_periapsis( Equinoctial const & EQ ) {
    real_type e = hypot(EQ.f,EQ.g);
    return EQ.p/(1+e);
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  //! \name Single Cartesian components from the equinoctial elements
  //! Components in the inertial frame of the position and of the velocity,
  //! same formulas as equinoctial_to_point_and_velocity.  `EQ` are the
  //! equinoctial elements, `L` the true longitude (rad) and `muS` the
  //! gravitational parameter \f$ \mu \f$ (velocity only).
  //! @{

  //! \f$ x \f$ component of the position.
  real_type equinoctial_to_x( Equinoctial const & EQ, real_type L );
  //! \f$ y \f$ component of the position.
  real_type equinoctial_to_y( Equinoctial const & EQ, real_type L );
  //! \f$ z \f$ component of the position.
  real_type equinoctial_to_z( Equinoctial const & EQ, real_type L );
  //! \f$ v_x \f$ component of the velocity.
  real_type equinoctial_to_vx( Equinoctial const & EQ, real_type L, real_type muS );
  //! \f$ v_y \f$ component of the velocity.
  real_type equinoctial_to_vy( Equinoctial const & EQ, real_type L, real_type muS );
  //! \f$ v_z \f$ component of the velocity.
  real_type equinoctial_to_vz( Equinoctial const & EQ, real_type L, real_type muS );
  //! @}

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  //! Distance from the attractor \f$ r=p/(1+f\cos L+g\sin L) \f$.
  //! \param[in] EQ equinoctial elements
  //! \param[in] L  true longitude (rad)
  real_type equinoctial_to_radius( Equinoctial const & EQ, real_type L );
  //! Speed \f$ |\mathbf{v}|=\sqrt{\mu\,(1+f^2+g^2+2f\cos L+2g\sin L)/p} \f$.
  //! \param[in] EQ  equinoctial elements
  //! \param[in] L   true longitude (rad)
  //! \param[in] muS gravitational parameter \f$ \mu \f$
  real_type equinoctial_to_velocity( Equinoctial const & EQ, real_type L, real_type muS );

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  //! Solve the elliptic Kepler equation \f$ E-e\sin E=M \f$ (\f$ 0\le e\le1 \f$);
  //! the result is in \f$ [0,2\pi] \f$ (M is reduced to \f$ [0,2\pi) \f$).
  //! Raises an error if \f$ e \f$ is out of range or the iteration does not converge.
  real_type mean_anomaly_to_E( real_type M, real_type e );
  //! Solve the hyperbolic Kepler equation \f$ e\sinh H-H=M \f$, \f$ e>1 \f$
  //! (M is not reduced; \f$ H(-M)=-H(M) \f$).
  real_type mean_anomaly_to_H( real_type M, real_type e );

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  //! True anomaly \f$ \theta \f$ from the eccentric (\f$ e\le1 \f$) or hyperbolic
  //! (\f$ e>1 \f$) anomaly: \f$ \theta=2\,{\rm atan2}(\sqrt{1+e}\sin\frac{E}{2},\sqrt{1-e}\cos\frac{E}{2}) \f$
  //! (elliptic) or \f$ \theta=2\arctan(\sqrt{\tfrac{e+1}{e-1}}\tanh\frac{H}{2}) \f$
  //! (hyperbolic, `E` is then the hyperbolic anomaly \f$ H \f$).
  //! \param[in] E eccentric or hyperbolic anomaly (rad)
  //! \param[in] e eccentricity
  //! \note The elliptic branch uses \c atan2 of \f$ E/2 \f$, i.e. \f$ E \f$ is
  //!       implicitly reduced to \f$ (-2\pi,2\pi] \f$: the number of revolutions is not kept.
  real_type eccentric_anomaly_to_true_anomaly( real_type E, real_type e );
  //! Elliptic case only of eccentric_anomaly_to_true_anomaly():
  //! \f$ \theta=2\,{\rm atan2}(\sqrt{1+e}\sin\frac{E}{2},\sqrt{1-e}\cos\frac{E}{2}) \f$.
  //! \param[in] E eccentric anomaly (rad)
  //! \param[in] e eccentricity, \f$ 0\le e<1 \f$ (not checked)
  real_type E_to_true_anomaly( real_type E, real_type e );
  //! Hyperbolic case: \f$ \theta=2\arctan(\sqrt{\tfrac{e+1}{e-1}}\tanh\frac{H}{2}) \f$.
  //! \param[in] H hyperbolic anomaly (rad)
  //! \param[in] e eccentricity, \f$ e>1 \f$ (not checked)
  //! \todo the source carries a "to be checked" note on the revolution counting.
  real_type H_to_true_anomaly( real_type H, real_type e );
  //! Mean anomaly \f$ M \f$ from the true anomaly \f$ \theta \f$ (rad), elliptic
  //! (\f$ M=E-e\sin E \f$ with \f$ E \f$ from \c atan2, so the revolutions are
  //! not kept) or hyperbolic (\f$ M=e\sinh H-H \f$, error if \f$ \theta \f$ is
  //! beyond the asymptote).
  //! \param[in] theta true anomaly (rad)
  //! \param[in] e     eccentricity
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

  //!
  //! Convert the Keplerian elements to the equinoctial ones.  The
  //! representation is retrograde when \f$ i \f$ (reduced to \f$ (-\pi,\pi] \f$)
  //! satisfies \f$ |i|>\pi/2 \f$ (see Equinoctial).
  //! \param[in]  K  Keplerian elements
  //! \param[out] EQ equinoctial elements (including the `retrograde` flag)
  //!
  void
  from_Keplerian_to_Equinoctial(
    Keplerian const & K,
    Equinoctial &     EQ
  );

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  //!
  //! As above, also converting the true anomaly into the true longitude
  //! \f$ L=\omega+\theta+\Omega \f$ (prograde) or
  //! \f$ L=\omega+\theta-\Omega \f$ (retrograde).
  //! \param[in]  K     Keplerian elements
  //! \param[in]  theta true anomaly (rad)
  //! \param[out] EQ    equinoctial elements
  //! \param[out] L     true longitude (rad)
  //!
  void
  from_Keplerian_to_Equinoctial(
    Keplerian const & K,  real_type   theta,
    Equinoctial &     EQ, real_type & L
  );

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  //!
  //! Convert the equinoctial elements to the Keplerian ones:
  //! \f$ e=\sqrt{f^2+g^2} \f$, \f$ a=p/(1-e^2) \f$,
  //! \f$ i=2\arctan\sqrt{h^2+k^2} \f$ (\f$ \pi \f$ minus it if retrograde),
  //! \f$ \Omega={\rm atan2}(k,h) \f$,
  //! \f$ \omega={\rm atan2}(g,f)\mp\Omega \f$ (\f$ - \f$ prograde, \f$ + \f$ retrograde).
  //! Angles are the raw \c atan2 values, in \f$ (-\pi,\pi] \f$ (\f$ \omega \f$ may
  //! fall slightly outside).
  //! \param[in]  EQ equinoctial elements
  //! \param[out] K  Keplerian elements
  //!
  void
  from_equinoctial_to_Keplerian(
    Equinoctial const & EQ,
    Keplerian &         K
  );

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  //!
  //! As above, also converting the true longitude to the true anomaly
  //! \f$ \theta=L-\omega\mp\Omega \f$ (\f$ - \f$ prograde, \f$ + \f$ retrograde),
  //! not reduced to a fixed interval.
  //! \param[in]  EQ    equinoctial elements
  //! \param[in]  L     true longitude (rad)
  //! \param[out] K     Keplerian elements
  //! \param[out] theta true anomaly (rad)
  //!
  void
  from_equinoctial_to_Keplerian(
    Equinoctial const & EQ, real_type   L,
    Keplerian & K,          real_type & theta
  );

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  //!
  //! Unit vectors \f$ (\hat{f},\hat{g},\hat{w}) \f$ of the equinoctial frame
  //! in the inertial frame (\f$ \hat{w} \f$ is along the angular momentum).
  //! \param[in]  EQ equinoctial elements
  //! \param[out] f  \f$ \hat{f} \f$ (pointing to the origin of the longitude \f$ L \f$)
  //! \param[out] g  \f$ \hat{g} \f$
  //! \param[out] w  \f$ \hat{w} \f$
  //!
  void
  equinoctial_to_reference(
    Equinoctial const & EQ,
    real_type           f[3],
    real_type           g[3],
    real_type           w[3]
  );

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  //!
  //! Perifocal-to-inertial rotation of the Keplerian elements: columns of
  //! \f$ R_z(\Omega)R_x(i)R_z(\omega) \f$, i.e. the unit vectors \f$ X \f$
  //! (toward the periapsis), \f$ Y \f$ (in the orbit plane, \f$ 90^\circ \f$
  //! ahead) and \f$ Z \f$ (angular momentum direction).
  //! \param[in]  K Keplerian elements
  //! \param[out] X,Y,Z components of the three unit vectors in the inertial frame
  //!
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

  //!
  //! Position \f$ \mathbf{r}=r(\cos L\,\hat{f}+\sin L\,\hat{g}) \f$ in the
  //! inertial frame, \f$ r=p/(1+f\cos L+g\sin L) \f$.
  //! \param[in]  EQ equinoctial elements
  //! \param[in]  L  true longitude (rad)
  //! \param[out] P  position vector
  //!
  void
  equinoctial_to_point(
    Equinoctial const & EQ,
    real_type           L,
    real_type           P[3]
  );

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  //!
  //! Velocity vector in the inertial frame (same formulas as the
  //! equinoctial_to_vx, equinoctial_to_vy, equinoctial_to_vz).
  //! \param[in]  EQ  equinoctial elements
  //! \param[in]  L   true longitude (rad)
  //! \param[in]  muS gravitational parameter \f$ \mu \f$
  //! \param[out] V   velocity vector
  //!
  void
  equinoctial_to_velocity(
    Equinoctial const & EQ,
    real_type           L,
    real_type           muS,
    real_type           V[3]
  );

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  //!
  //! Position and velocity in the inertial frame (equinoctial_to_point and
  //! equinoctial_to_velocity evaluated together).
  //! \param[in]  EQ  equinoctial elements
  //! \param[in]  L   true longitude (rad)
  //! \param[in]  muS gravitational parameter \f$ \mu \f$
  //! \param[out] P   position vector
  //! \param[out] V   velocity vector
  //!
  void
  equinoctial_to_point_and_velocity(
    Equinoctial const & EQ,
    real_type           L,
    real_type           muS,
    real_type           P[3],
    real_type           V[3]
  );

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  //!
  //! Radial-transversal-normal (RTN) unit vectors from a Cartesian state:
  //! \f$ \hat{r}=\mathbf{r}/|\mathbf{r}| \f$,
  //! \f$ \hat{n}=\mathbf{r}\times\mathbf{v}/|\mathbf{r}\times\mathbf{v}| \f$,
  //! \f$ \hat{t}=\hat{n}\times\hat{r} \f$.
  //! \param[in]  P  position
  //! \param[in]  V  velocity
  //! \param[out] Dr radial unit vector
  //! \param[out] Dt transversal unit vector
  //! \param[out] Dn normal unit vector
  //!
  void
  point_and_velocity_to_Frenet_RTN(
    dvec3_t const & P,
    dvec3_t const & V,
    dvec3_t       & Dr,
    dvec3_t       & Dt,
    dvec3_t       & Dn
  );

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  //!
  //! RTN unit vectors (see point_and_velocity_to_Frenet_RTN) computed
  //! directly from the equinoctial elements and the true longitude.
  //! \param[in]  EQ equinoctial elements
  //! \param[in]  L  true longitude (rad)
  //! \param[out] Dr radial unit vector
  //! \param[out] Dt transversal unit vector
  //! \param[out] Dn normal unit vector
  //!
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

  //!
  //! Express a vector given in the RTN frame in the inertial frame:
  //! \f$ T_{xyz}=T_r\hat{r}+T_t\hat{t}+T_n\hat{n} \f$, the frame being
  //! given by equinoctial_to_Frenet_RTN.
  //! \param[in]  EQ   equinoctial elements
  //! \param[in]  L    true longitude (rad)
  //! \param[in]  Trtn components \f$ (T_r,T_t,T_n) \f$
  //! \param[out] Txyz components in the inertial frame
  //!
  void
  equinoctial_Trtn_to_Txyz(
    Equinoctial const & EQ,
    real_type           L,
    dvec3_t     const & Trtn,
    dvec3_t           & Txyz
  );

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  //!
  //! As equinoctial_Trtn_to_Txyz but the RTN frame is built from the
  //! Cartesian state (point_and_velocity_to_Frenet_RTN).
  //! \param[in]  P    position
  //! \param[in]  V    velocity
  //! \param[in]  Trtn components \f$ (T_r,T_t,T_n) \f$
  //! \param[out] Txyz components in the inertial frame
  //!
  void
  point_and_velocity_Trtn_to_Txyz(
    dvec3_t const & P,
    dvec3_t const & V,
    dvec3_t const & Trtn,
    dvec3_t       & Txyz
  );

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  //!
  //! Inverse of equinoctial_Trtn_to_Txyz: projection of an inertial vector on
  //! the RTN unit vectors, \f$ T_r=T_{xyz}\cdot\hat{r} \f$, etc.
  //! \param[in]  EQ   equinoctial elements
  //! \param[in]  L    true longitude (rad)
  //! \param[in]  Txyz components in the inertial frame
  //! \param[out] Trtn components \f$ (T_r,T_t,T_n) \f$
  //!
  void
  equinoctial_Txyz_to_Trtn(
    Equinoctial const & EQ,
    real_type           L,
    dvec3_t     const & Txyz,
    dvec3_t           & Trtn
  );

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  //!
  //! Inverse of point_and_velocity_Trtn_to_Txyz.
  //! \param[in]  P    position
  //! \param[in]  V    velocity
  //! \param[in]  Txyz components in the inertial frame
  //! \param[out] Trtn components \f$ (T_r,T_t,T_n) \f$
  //!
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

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
 |      Via Mesiano 77, I-38050 Trento, Italy                               |
 |      email: enrico.bertolazzi@unitn.it                                   |
 |                                                                          |
\*--------------------------------------------------------------------------*/

#pragma once

#ifndef ASTRO_dot_HH
#define ASTRO_dot_HH

#if !defined(GENERIC_CONTAINER_HH) && !defined(GENERIC_CONTAINER_dot_HH)
  #include "GenericContainer/GenericContainer.hh"
#endif

#include <cmath>
#include <numbers>
#include <string>
#include <string_view>
#include <vector>

#if defined(__clang__)
#pragma clang diagnostic ignored "-Wsign-compare"
#elif defined(__llvm__) || defined(__GNUC__)
#pragma GCC diagnostic ignored "-Wsign-compare"
#endif

#ifdef NO_SYSTEM_UTILS
  #include "Utils.hh"
  #include "Utils_Console.hh"
  #include "Utils_eigen.hh"
  #include "Utils_Poly.hh"
  #include "Utils_autodiff.hh"
#else
  #include <Utils.hh>
  #include <Utils_Console.hh>
  #include <Utils_eigen.hh>
  #include <Utils_Poly.hh>
  #include <Utils_autodiff.hh>
#endif

//!
//! Orbital mechanics: Keplerian orbits, element conversions, Kepler
//! equation, Lambert problem and minimum DeltaV transfers.
//!
namespace AstroLib {
  using GC_namespace::GenericContainer;
  using GC_namespace::ostream_type;
  using GC_namespace::real_type;

  //! Integer type used by the library (the integer type of GenericContainer).
  using integer = GC_namespace::int_type;

  using std::string;
  using std::string_view;

  using Utils::m_pi;
  using Utils::m_2pi;
  using Utils::m_pi_2;
  using Utils::power2;
  using Utils::power3;

  //! Fixed size column vector of 3 reals (positions, velocities, unit vectors).
  using dvec3_t = Eigen::Matrix<real_type,3,1>;
  //! Dynamic size column vector of reals.
  using dvec_t  = Eigen::Matrix<real_type,Eigen::Dynamic,1>;
  //! Dynamic size matrix of reals.
  using dmat_t  = Eigen::Matrix<real_type,Eigen::Dynamic,Eigen::Dynamic>;

  /*
  //               _            _ _  __  __
  //    __ _ _   _| |_ ___   __| (_)/ _|/ _|
  //   / _` | | | | __/ _ \ / _` | | |_| |_
  //  | (_| | |_| | || (_) | (_| | |  _|  _|
  //   \__,_|\__,_|\__\___/ \__,_|_|_| |_|
  */

  using autodiff::detail::DualOrder;
  //! Dual number of derivative order `N` (autodiff `HigherOrderDual<N,real_type>`).
  template <size_t N>      using DualN = autodiff::detail::HigherOrderDual<N,real_type>;
  //! Dual number with the derivative order required by the types `T...` (autodiff `DualOrder`).
  template <typename... T> using DualT = DualN<DualOrder<T...>::value>;

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  //!
  //! Convert angle in degrees to radiants.
  //!
  template <typename T>
  constexpr
  auto
  degrees_to_radiants( T const & deg )
  { return (std::numbers::pi_v<real_type>/180)*deg; }

  //!
  //! Convert angle in radiants to degrees.
  //!
  template <typename T>
  constexpr
  auto
  radiants_to_degrees( T const & rad )
  { return (180/std::numbers::pi_v<real_type>)*rad; }

  /*  _             __  _              __     _
  // |_)  /\  |\ | /__ |_ __ /\  |\ | /__ |  |_
  // | \ /--\ | \| \_| |_   /--\ | \| \_| |_ |_
  */
  //! Add or remove multiple of \f$ 2\pi \f$ to an angle in order to put it in the range \f$ [0,2\pi] \f$.
  template <typename T>
  inline
  void
  angle_in_range( T & ang ) {
    using Utils::m_2pi;
    ang -= m_2pi * floor(ang/m_2pi);
    while ( ang < 0     ) ang += m_2pi;
    while ( ang > m_2pi ) ang -= m_2pi;
  }

  //! Add or remove multiple of \f$ 2\pi \f$ to an angle  in order to put it in the range \f$ [-\pi,\pi]\f$.
  template <typename T>
  inline
  void
  angle_in_range_symm( T & ang ) {
    using Utils::m_2pi;
    using Utils::m_pi;
    ang -= m_2pi * floor(ang/m_2pi);
    while ( ang < -m_pi ) ang += m_2pi;
    while ( ang >  m_pi ) ang -= m_2pi;
  }

}

#include "Astro/Units.hxx"
#include "Astro/Kepler.hxx"
#include "Astro/Dynamics.hxx"
#include "Astro/Environment.hxx"
#include "Astro/Rocket.hxx"

#include <string>

namespace AstroLib {

  using std::vector;

  //!
  //! \class Astro
  //!
  //! Unperturbed (Keplerian) orbit of a body (planet, asteroid, spacecraft)
  //! around an attractor of gravitational parameter \f$ \mu \f$ (`muS`),
  //! elliptic (\f$ e\le1 \f$) or hyperbolic (\f$ e>1 \f$, \f$ a<0 \f$).
  //!
  //! The orbit is stored both with the modified equinoctial elements
  //! (Equinoctial, with the retrograde flag convention described there) and
  //! with the classical Keplerian ones (Keplerian), plus the epoch
  //! \f$ t_0 \f$ and the position on the orbit at the epoch
  //! (mean anomaly \f$ M_0 \f$, true anomaly \f$ \theta_0 \f$, true
  //! longitude \f$ L_0 \f$).  The motion is
  //! \f[
  //!   M(t) = M_0 + \dot{M}\,(t-t_0),\qquad \dot{M}=\sqrt{\mu}\,|a|^{-3/2}
  //! \f]
  //! and the true longitude is \f$ L=\theta+\omega+I\,\Omega \f$ with
  //! \f$ I=+1 \f$ (prograde) or \f$ I=-1 \f$ (retrograde).
  //!
  //! \par Units
  //! The class is unit agnostic: lengths, times and \f$ \mu \f$ must be consistent
  //! (e.g. AU, days and muSun_UA3DAY2, see Units.hxx).  Angles are in
  //! radians.  The epoch \f$ t_0 \f$ and every time `t` are expressed in the
  //! time unit of \f$ \mu \f$ (days with the heliocentric units of Units.hxx).
  //!
  //! \par Inertial frame
  //! Positions, velocities, accelerations and jerks are the components in
  //! the inertial frame \f$ xyz \f$ in which the elements are defined (the
  //! reference plane has normal \f$ z \f$).
  //!
  //! \par Cartesian derivatives
  //! The methods named acceleration and jerk return the first and second
  //! time derivative of the *velocity* of the unperturbed Keplerian motion.
  //!
  //! Most methods are `const`; the object is modified only by the `setup*`
  //! family, make_retrograde() and make_not_retrograde().
  //!
  class Astro {

    string m_name; //!< name of the body

  protected:

    // mantengo entrambe le rappresentazioni
    Equinoctial m_EQ; //!< equinoctial elements (including the retrograde flag)
    Keplerian   m_K;  //!< Keplerian elements

    real_type   m_t0{0};       //!< epoch \f$ t_0 \f$ (time unit of \f$ \mu \f$, days in the heliocentric units)
    real_type   m_M0{0};       //!< mean anomaly corresponding to time t0 (rad)
    real_type   m_M0_theta0{0};//!< \f$ \partial M_0/\partial\theta_0 \f$ (cached by M0_Mdot_grad_eval())
    real_type   m_M0_e{0};     //!< \f$ \partial M_0/\partial e \f$ (cached by M0_Mdot_grad_eval())
    real_type   m_theta0{0};   //!< true anomaly at time t0 (rad)
    real_type   m_L0{0};       //!< true longitude at time t0 (rad)
    real_type   m_Mdot{0};     //!< mean motion \f$ \dot{M}=\sqrt{\mu}|a|^{-3/2} \f$ (rad per time unit)
    real_type   m_Mdot_p{0};   //!< \f$ \partial\dot{M}/\partial p \f$
    real_type   m_Mdot_f{0};   //!< \f$ \partial\dot{M}/\partial f \f$
    real_type   m_Mdot_g{0};   //!< \f$ \partial\dot{M}/\partial g \f$
    real_type   m_muS{0};      //!< gravitational parameter of the attractor (attorno a quale astro gira)

    //! Recompute the mean motion \f$ \dot{M} \f$ and the cached gradients
    //! \f$ \partial\dot{M}/\partial(p,f,g) \f$, \f$ \partial M_0/\partial(\theta_0,e) \f$
    //! from the current elements (called by every `setup*` and make_*retrograde).
    void M0_Mdot_grad_eval();

  public:

    //! Default constructor: an empty object named `"noname"` (call a `setup*` method before use).
    Astro( );
    //! Construct an empty object with the given name (call a `setup*` method before use).
    explicit Astro( string_view );
    //! Copy constructor.
    Astro( Astro const & )             = default;
    //! Move constructor.
    Astro( Astro && )                  = default;
    //! Copy assignment.
    Astro & operator = ( Astro const & ) = default;
    //! Move assignment.
    Astro & operator = ( Astro && )      = default;
    ~Astro()                           = default;

    //! Name of the body.
    string_view name() const { return m_name; }

    //! Check that the equinoctial elements and \f$ L_0 \f$ are consistent,
    //! see check_EQ_for_consistency().
    bool check_for_consistency() const;

    //! Multi-line text with name, retrograde/normal mode, \f$ t_0, \dot{M}, M_0, L(t_0), \mu \f$,
    //! period and both sets of elements (angles of the Keplerian set in degrees).
    string info() const;

    //! Write info() followed by a newline on `stream`; returns `*this`.
    Astro const &
    info( ostream_type & stream ) const {
      stream << this->info() << '\n';
      return *this;
    }

    //! \name Setup of the orbit
    //! Each setup method defines the orbit, the epoch and the attractor and
    //! returns `*this` (the Cartesian-state version returns `true`).
    //! Angles are in radians and `muS` is the gravitational parameter of the attractor.
    //! @{

    //!
    //! Setup with Keplerian elements.  The equinoctial elements and
    //! \f$ \theta_0 \f$ (by solving the Kepler equation for `M0`),
    //! \f$ L_0 \f$ and the mean motion are then computed.
    //!
    //! \param[in] n     name of the body
    //! \param[in] t0    epoch (time unit of \f$ \mu \f$)
    //! \param[in] a     semi-major axis (negative for hyperbolic orbits)
    //! \param[in] e     eccentricity
    //! \param[in] Omega longitude of the ascending node \f$ \Omega \f$ (rad), NB: before `omega`
    //! \param[in] omega argument of the periapsis \f$ \omega \f$ (rad)
    //! \param[in] i     inclination (rad)
    //! \param[in] M0    mean anomaly at the epoch (rad)
    //! \param[in] muS   gravitational parameter of the attractor
    //!
    Astro const &
    setup_Keplerian(
      string_view n,
      real_type   t0,
      real_type   a,
      real_type   e,
      real_type   Omega,
      real_type   omega,
      real_type   i,
      real_type   M0,
      real_type   muS
    );

    //!
    //! Setup with modified equinoctial elements.  The Keplerian elements,
    //! \f$ \theta_0=L_0-{\rm atan2}(g,f) \f$, \f$ M_0 \f$ and the mean
    //! motion are then computed.  An error is raised if `p` is not positive and
    //! a warning is issued if \f$ h^2+k^2>1 \f$.
    //!
    //! \param[in] n          name of the body
    //! \param[in] t0         epoch (time unit of \f$ \mu \f$)
    //! \param[in] p          semi-latus rectum \f$ p=a(1-e^2) \f$
    //! \param[in] f,g        \f$ e\cos(\omega+I\Omega) \f$, \f$ e\sin(\omega+I\Omega) \f$
    //! \param[in] h,k        \f$ \tan^I(i/2)\cos\Omega \f$, \f$ \tan^I(i/2)\sin\Omega \f$
    //! \param[in] retrograde representation flag (see Equinoctial)
    //! \param[in] L0         true longitude at the epoch (rad)
    //! \param[in] muS        gravitational parameter of the attractor
    //!
    Astro const &
    setup_Equinoctial(
      string_view n,
      real_type   t0,
      real_type   p,
      real_type   f,
      real_type   g,
      real_type   h,
      real_type   k,
      bool        retrograde,
      real_type   L0,
      real_type   muS
    );

    //! Same as setup_Keplerian() with the elements packed in a Keplerian struct (`M0` is the mean anomaly at `t0`).
    Astro const &
    setup(
      string_view       n,
      real_type         t0,
      Keplerian const & K,
      real_type         M0,
      real_type         muS
    ) {
      return setup_Keplerian( n, t0, K.a, K.e, K.Omega, K.omega, K.i, M0, muS );
    }

    //! Same as setup_Equinoctial() with the elements packed in an Equinoctial struct (`L` is the true longitude at `t0`).
    Astro const &
    setup(
      string_view         n,
      real_type           t0,
      Equinoctial const & EQ,
      real_type           L,
      real_type           muS
    ) {
      return setup_Equinoctial( n, t0, EQ.p, EQ.f, EQ.g, EQ.h, EQ.k, EQ.retrograde, L, muS );
    }

    //! Setup from a Cartesian state, with name; see the overload without name.
    bool
    setup_using_point_and_velocity(
      string_view     n,
      dvec3_t const & P,
      dvec3_t const & V,
      real_type       muS,
      real_type       t0
    ) {
      m_name = n;
      return setup_using_point_and_velocity( P, V, muS, t0 );
    }

    //!
    //! Setup from the Cartesian state at the epoch, using
    //! point_and_velocity_to_Equinoctial_and_Keplerian() (circular and
    //! equatorial orbits are handled without singularities).
    //! The name is left unchanged.
    //!
    //! \param[in] P   position at time `t0` (inertial frame)
    //! \param[in] V   velocity at time `t0` (inertial frame)
    //! \param[in] muS gravitational parameter of the attractor
    //! \param[in] t0  epoch
    //! \return always `true` (invalid input raises an error)
    //!
    bool
    setup_using_point_and_velocity(
      dvec3_t const & P,
      dvec3_t const & V,
      real_type       muS,
      real_type       t0
    );

    //! Check the equinoctial parameters: \f$ p>0 \f$ and \f$ h^2+k^2\le1 \f$.
    bool
    check_parameters( Equinoctial const & EQ ) const {
      real_type p = EQ.p;
      real_type h = EQ.h;
      real_type k = EQ.k;
      return p > 0 && h*h+k*k <= 1;
    }

    //!
    //! Setup from a GenericContainer: the Keplerian version (keys `name`, `t0`,
    //! `a`, `e`, `Omega`, `omega`, `i`, `M0`, `muS`) is used if the key `i`
    //! exists, otherwise the equinoctial one (keys `name`, `t0`, `p`, `f`, `g`,
    //! `h`, `k`, `retrograde`, `L`, `muS`, where `L` is \f$ L_0 \f$).
    //!
    Astro const &
    setup( GenericContainer & vars ) {
      if ( vars.exists("i") ) setup_Keplerian( vars("name").get_string(), vars );
      else                    setup_Equinoctial( vars("name").get_string(), vars );
      return *this;
    }

    //! Keplerian setup from a GenericContainer with the keys `t0`, `a`, `e`, `Omega`, `omega`, `i`, `M0`, `muS`.
    Astro const & setup_Keplerian   ( string_view n, GenericContainer const & vars );
    //! Equinoctial setup from a GenericContainer with the keys `t0`, `p`, `f`, `g`, `h`, `k`, `retrograde` (bool or integer), `L`, `muS`.
    Astro const & setup_Equinoctial ( string_view n, GenericContainer const & vars );
    //! @}

    //! \name Elements, anomalies and true longitude
    //! @{

    //! Equinoctial elements of the orbit.
    Equinoctial const & get_EQ() const { return m_EQ; }
    //! Keplerian elements of the orbit.
    Keplerian   const & get_K()  const { return m_K;  }

    //real_type fromL0toM0( real_type L0 ) const;

    //! Mean anomaly \f$ M(t)=M_0+\dot{M}(t-t_0) \f$ (rad), not reduced to \f$ [0,2\pi) \f$.
    real_type mean_anomaly ( real_type t ) const { return m_M0 + (t-m_t0) * m_Mdot; }
    //! True anomaly \f$ \theta(t) \f$ (rad) from the eccentric (or hyperbolic) anomaly at time `t`
    //! (see eccentric_anomaly_to_true_anomaly() for the branch of the result).
    real_type true_anomaly ( real_type t ) const; // true anormality
    //! True longitude \f$ L(t)=\theta(t)+\omega+I\,\Omega \f$ (rad).
    //! For elliptic orbits it is periodic in `t`: it belongs to
    //! \f$ [\omega+I\Omega,\omega+I\Omega+2\pi] \f$ (use L_orbital(t0,dt) to keep the revolutions).
    real_type L_orbital    ( real_type t ) const;
    //! First time derivative \f$ \dot{L}(t) \f$ of the true longitude (rad per time unit).
    real_type L_orbital_D  ( real_type t ) const;
    //! Second time derivative \f$ \ddot{L}(t) \f$ of the true longitude.
    real_type L_orbital_DD ( real_type t ) const;
    //! True longitude at time `t0+dt` with the revolutions counted starting from `t0`
    //! (continuous in `dt`; elliptic orbits; for hyperbolic orbits it is `L_orbital(t0+dt)`).
    //! \param[in] t0 initial time (NB: it is NOT the epoch of the orbit)
    //! \param[in] dt time increment
    real_type L_orbital    ( real_type t0, real_type dt ) const;

    //!
    //! Eccentric anomaly \f$ E \f$ (elliptic orbits) for the mean anomaly `M`
    //! and its time derivatives \f$ \dot{E},\ddot{E},\dddot{E} \f$
    //! obtained by differentiating \f$ E-e\sin E=M_0+\dot{M}(t-t_0) \f$.
    //! \param[in]  M       mean anomaly (rad)
    //! \param[out] Evalues `Evalues[0]=E` (in \f$ [0,2\pi] \f$), `Evalues[k]` = k-th time derivative, `k<=nderiv`
    //! \param[in]  nderiv  highest derivative order required (0..3); `Evalues` must have `nderiv+1` entries
    //!
    void mean_anomaly_to_E( real_type M, real_type Evalues[], integer nderiv ) const;
    //! Hyperbolic version of mean_anomaly_to_E(): hyperbolic anomaly \f$ H \f$ solving
    //! \f$ e\sinh H-H=M \f$ and its time derivatives (`Evalues[0]=H`; `M` is not reduced).
    void mean_anomaly_to_H( real_type M, real_type Evalues[], integer nderiv ) const;

    //! Longitude of the periapsis \f$ \omega+\Omega \f$ reduced to \f$ [0,2\pi] \f$ (rad).
    real_type latitude_of_periapsis() const;
    //! Longitude of the apoapsis \f$ \omega+\Omega+\pi \f$ reduced to \f$ [0,2\pi] \f$ (rad).
    real_type latitude_of_apoapsis() const;
    //! @}

    //! \name Access to the elements
    //! Equinoctial (`*_orbital` of p, f, g, h, k) and Keplerian (`*_orbital` of a, e, i, Omega, omega)
    //! elements and the state at the epoch.  Angles in radians.
    //! @{

    //! Semi-latus rectum \f$ p \f$.
    real_type p_orbital()  const { return m_EQ.p; }
    //! Equinoctial element \f$ f \f$.
    real_type f_orbital()  const { return m_EQ.f; }
    //! Equinoctial element \f$ g \f$.
    real_type g_orbital()  const { return m_EQ.g; }
    //! Equinoctial element \f$ h \f$.
    real_type h_orbital()  const { return m_EQ.h; }
    //! Equinoctial element \f$ k \f$.
    real_type k_orbital()  const { return m_EQ.k; }
    //! `true` if the equinoctial representation is the retrograde one (see Equinoctial).
    bool      retrograde() const { return m_EQ.retrograde; }

    //! Semi-major axis \f$ a \f$ (negative for hyperbolic orbits).
    real_type a_orbital()     const { return m_K.a; }
    //! Eccentricity \f$ e \f$.
    real_type e_orbital()     const { return m_K.e; }
    //! Inclination \f$ i \f$ (rad).
    real_type i_orbital()     const { return m_K.i; }
    //! Longitude of the ascending node \f$ \Omega \f$ (rad).
    real_type Omega_orbital() const { return m_K.Omega; }
    //! Argument of the periapsis \f$ \omega \f$ (rad).
    real_type omega_orbital() const { return m_K.omega; }

    //! Epoch \f$ t_0 \f$.
    real_type t0_orbital()     const { return m_t0; }
    //! Mean anomaly at the epoch \f$ M_0 \f$ (rad).
    real_type M0_orbital()     const { return m_M0; } // mean anomaly al time t0
    //! True longitude at the epoch \f$ L_0 \f$ (rad).
    real_type L0_orbital()     const { return m_L0; }
    //! True anomaly at the epoch \f$ \theta_0 \f$ (rad).
    real_type theta0_orbital() const { return m_theta0; }
    //! @}

    //! \name Time, revolutions and anomalies
    //! @{

    //integer numRevolution( real_type t ) const { return std::floor((t-t0)/period()-M0/m_2pi); }
    //! Number of complete revolutions \f$ \lfloor M(t)/2\pi\rfloor \f$ (can be negative).
    integer number_of_revolution( real_type t ) const { return integer(std::floor(mean_anomaly(t)/m_2pi)); }

    //!
    //! Time at which the true longitude equals `L`, in the interval
    //! \f$ [t_{base},t_{base}+T] \f$ (\f$ T \f$ = period).  Elliptic orbits only
    //! (an error is raised otherwise).
    //! \param[in] t base time (lower bound of the returned time)
    //! \param[in] L true longitude (rad), any multiple of \f$ 2\pi \f$ is accepted
    //!
    real_type time_from_L_angle( real_type t, real_type L ) const;

    //! Distance from the attractor at time `t`.
    real_type radius( real_type t ) const { return equinoctial_to_radius(m_EQ,L_orbital(t)); }
    //! Speed \f$ |\mathbf{v}| \f$ at time `t`.
    real_type absolute_velocity( real_type t ) const { return equinoctial_to_velocity(m_EQ,L_orbital(t),m_muS); }

    //!
    //! Eccentric anomaly \f$ E \f$ (\f$ e\le1 \f$) or hyperbolic anomaly \f$ H \f$ (\f$ e>1 \f$)
    //! at time `t` and its time derivatives, see mean_anomaly_to_E().
    //! \param[in]  t      time
    //! \param[out] E      `E[0]` anomaly, `E[k]` k-th time derivative (`k<=nderiv`)
    //! \param[in]  nderiv highest derivative order (0..3)
    //!
    void eval_E( real_type t, real_type E[], integer nderiv ) const;
    //!
    //! True longitude \f$ L(t) \f$ and its time derivatives up to order
    //! `nderiv` (chain rule from the derivatives of \f$ E \f$ or \f$ H \f$).
    //! \param[in]  t      time
    //! \param[out] L      `L[0]=L(t)`, `L[k]` k-th time derivative (`k<=nderiv`)
    //! \param[in]  nderiv highest derivative order (0..3)
    //!
    void eval_L( real_type t, real_type L[], integer nderiv ) const;
    //! @}

    //! \name Cartesian state
    //! Components in the inertial frame.  The `*_by_L` versions take the true
    //! longitude (rad) instead of the time; the vector overloads fill
    //! `P[0..2]`, or an Eigen `dvec3_t`, in order x, y, z.
    //! @{

    //! Position \f$ (x,y,z) \f$ at the true longitude `L`.
    void position_by_L( real_type L, real_type & x,  real_type & y,  real_type & z  ) const;
    //! Velocity \f$ (v_x,v_y,v_z) \f$ at the true longitude `L`.
    void velocity_by_L( real_type L, real_type & vx, real_type & vy, real_type & vz ) const;

    //! Position \f$ (x,y,z) \f$ at time `t`.
    void position     ( real_type t, real_type & x,  real_type & y,  real_type & z  ) const;
    //! Velocity \f$ (v_x,v_y,v_z) \f$ at time `t`.
    void velocity     ( real_type t, real_type & vx, real_type & vy, real_type & vz ) const;

    //! position and velocity at time t solving the Kepler equation only once
    void position_and_velocity( real_type t, dvec3_t & P, dvec3_t & V ) const;
    //! Time derivative of the velocity, \f$ \dot{\mathbf{v}}(t) \f$, of the Keplerian motion.
    void acceleration ( real_type t, real_type & ax, real_type & ay, real_type & az ) const;
    //! Second time derivative of the velocity, \f$ \ddot{\mathbf{v}}(t) \f$, of the Keplerian motion.
    void jerk         ( real_type t, real_type & jx, real_type & jy, real_type & jz ) const;
    //! @}

    //! \name Cartesian components as dual numbers (autodiff)
    //! The coordinate (or velocity component) as a function of the time
    //! `t`; the value is computed as the corresponding scalar methods and
    //! the dual part carries the derivatives with respect to the variable
    //! with which `t` was seeded: the chain rule uses the velocity,
    //! acceleration and jerk of the Keplerian motion (derivative order
    //! `N` up to 2, explicit instantiations in Astro_autodiff.cc).
    //! The overloads taking the generic type `T` select `N` with `DualOrder<T>`.
    //! @{

    //! x position as a dual number of time (order `N`).
    template <size_t N> DualN<N> x_position( DualN<N> const & t ) const;
    //! y position as a dual number of time (order `N`).
    template <size_t N> DualN<N> y_position( DualN<N> const & t ) const;
    //! z position as a dual number of time (order `N`).
    template <size_t N> DualN<N> z_position( DualN<N> const & t ) const;

    //! x velocity as a dual number of time (order `N`).
    template <size_t N> DualN<N> x_velocity( DualN<N> const & t ) const;
    //! y velocity as a dual number of time (order `N`).
    template <size_t N> DualN<N> y_velocity( DualN<N> const & t ) const;
    //! z velocity as a dual number of time (order `N`).
    template <size_t N> DualN<N> z_velocity( DualN<N> const & t ) const;

    //! x position, the dual order is deduced from the type `T` of `t`.
    template <typename T> DualT<T> x_position( T const & t ) const { constexpr size_t N{ DualOrder<T>::value }; return x_position<N>( DualN<N>(t) ); }
    //! y position, the dual order is deduced from the type `T` of `t`.
    template <typename T> DualT<T> y_position( T const & t ) const { constexpr size_t N{ DualOrder<T>::value }; return y_position<N>( DualN<N>(t) ); }
    //! z position, the dual order is deduced from the type `T` of `t`.
    template <typename T> DualT<T> z_position( T const & t ) const { constexpr size_t N{ DualOrder<T>::value }; return z_position<N>( DualN<N>(t) ); }

    //! x velocity, the dual order is deduced from the type `T` of `t`.
    template <typename T> DualT<T> x_velocity( T const & t ) const { constexpr size_t N{ DualOrder<T>::value }; return x_velocity<N>( DualN<N>(t) ); }
    //! y velocity, the dual order is deduced from the type `T` of `t`.
    template <typename T> DualT<T> y_velocity( T const & t ) const { constexpr size_t N{ DualOrder<T>::value }; return y_velocity<N>( DualN<N>(t) ); }
    //! z velocity, the dual order is deduced from the type `T` of `t`.
    template <typename T> DualT<T> z_velocity( T const & t ) const { constexpr size_t N{ DualOrder<T>::value }; return z_velocity<N>( DualN<N>(t) ); }
    //! @}

    //real_type x_position( real_type t ) const;
    //real_type y_position( real_type t ) const;
    //real_type z_position( real_type t ) const;

    //real_type x_velocity( real_type t ) const;
    //real_type y_velocity( real_type t ) const;
    //real_type z_velocity( real_type t ) const;

    //! \name Single components of acceleration and jerk
    //! Components of acceleration() (time derivative of the velocity) and of jerk() (its second derivative) at time `t`.
    //! @{

    //! \f$ x \f$ component of acceleration().
    real_type x_acceleration( real_type t ) const;
    //! \f$ y \f$ component of acceleration().
    real_type y_acceleration( real_type t ) const;
    //! \f$ z \f$ component of acceleration().
    real_type z_acceleration( real_type t ) const;

    //! \f$ x \f$ component of jerk().
    real_type x_jerk( real_type t ) const;
    //! \f$ y \f$ component of jerk().
    real_type y_jerk( real_type t ) const;
    //! \f$ z \f$ component of jerk().
    real_type z_jerk( real_type t ) const;
    //! @}

    //! \name Cartesian state in array form
    //! Overloads of position_by_L(), velocity_by_L(), position(), velocity(),
    //! acceleration() and jerk() that write the three components into a C
    //! array `[3]` (x, y, z) or into an Eigen 3-vector.
    //! @{

    //! Position at the true longitude `L` into `P[0..2]`.
    void
    position_by_L( real_type L, real_type P[3] ) const
    { this->position_by_L( L, P[0], P[1], P[2] ); }

    //! Velocity at the true longitude `L` into `V[0..2]`.
    void
    velocity_by_L( real_type L, real_type V[3] ) const
    { this->velocity_by_L( L, V[0], V[1], V[2] ); }

    //! Position at time `t` into `P[0..2]`.
    void
    position( real_type t, real_type P[3] ) const
    { this->position( t, P[0], P[1], P[2] ); }

    //! Velocity at time `t` into `V[0..2]`.
    void
    velocity( real_type t, real_type V[3] ) const
    { this->velocity( t, V[0], V[1], V[2] ); }

    //! acceleration() at time `t` into `A[0..2]`.
    void
    acceleration( real_type t, real_type A[3] ) const
    { this->acceleration( t, A[0], A[1], A[2] ); }

    //! jerk() at time `t` into `J[0..2]`.
    void
    jerk( real_type t, real_type J[3] ) const
    { this->jerk( t, J[0], J[1], J[2] ); }

    // Eigen 3 vec
    //! Position at the true longitude `L` into an Eigen 3-vector.
    void
    position_by_L( real_type L, dvec3_t & P ) const
    { position_by_L( L, P.data() ); }

    //! Velocity at the true longitude `L` into an Eigen 3-vector.
    void
    velocity_by_L( real_type L, dvec3_t & V ) const
    { velocity_by_L( L, V.data() ); }

    //! Position at time `t` into an Eigen 3-vector.
    void
    position( real_type t, dvec3_t & P ) const
    { position( t, P.data() ); }

    //! Velocity at time `t` into an Eigen 3-vector.
    void
    velocity( real_type t, dvec3_t & V ) const
    { velocity( t, V.data() ); }

    //! acceleration() at time `t` into an Eigen 3-vector.
    void
    acceleration( real_type t, dvec3_t & A ) const
    { acceleration( t, A.data() ); }

    //! jerk() at time `t` into an Eigen 3-vector.
    void
    jerk( real_type t, dvec3_t & J ) const
    { jerk( t, J.data() ); }
    //! @}

    //! \name Further accessors and derived quantities
    //! @{

    //! Keplerian elements in the order of the arguments: `e`, `a`, `i`, `Omega`, `omega` (NB: `e` before `a`).
    void
    get_Keplerian_orbital(
      real_type & e,
      real_type & a,
      real_type & i,
      real_type & Omega,
      real_type & omega
    ) const {
      e     = m_K.e;
      a     = m_K.a;
      i     = m_K.i;
      Omega = m_K.Omega;
      omega = m_K.omega;
    }

    //! Equinoctial elements `p`, `f`, `g`, `h`, `k` (the retrograde flag is available through retrograde()).
    void
    get_Equinoctial_orbital(
      real_type & p,
      real_type & f,
      real_type & g,
      real_type & h,
      real_type & k
    ) const {
      p = m_EQ.p;
      f = m_EQ.f;
      g = m_EQ.g;
      h = m_EQ.h;
      k = m_EQ.k;
    }

    //! Gravitational parameter \f$ \mu \f$ of the attractor.
    real_type get_muS()   const { return m_muS; }
    //! Orbital period \f$ 2\pi/\dot{M} \f$ (time unit of \f$ \mu \f$; formal value for hyperbolic orbits).
    real_type period()    const { return m_2pi/m_Mdot; }
    //! Apoapsis distance \f$ a(1+e) \f$ (meaningful for elliptic orbits only).
    real_type apoapsis()  const { return m_K.a*(1+m_K.e); }
    //! Periapsis distance \f$ a(1-e) \f$.
    real_type periapsis() const { return m_K.a*(1-m_K.e); }

    //! Speed at the true longitude `L`, see equinoctial_to_velocity().
    real_type
    absolute_velocity_by_angle( real_type L ) const
    { return equinoctial_to_velocity(m_EQ,L,m_muS); }

    //! True longitude \f$ L=\nu+\omega+I\,\Omega \f$ corresponding to the true anomaly `nu` (rad).
    real_type
    L_from_true_anomaly( real_type const nu ) const {
      if ( m_EQ.retrograde ) return nu - m_K.Omega + m_K.omega;
      else                   return nu + m_K.Omega + m_K.omega;
    }

    //! Distance from the attractor \f$ r(L)=p/(1+f\cos L+g\sin L) \f$ as dual number of the true longitude `L` (order `N`, up to 2).
    template <size_t N> DualN<N> radius_by_L( DualN<N> const & L ) const;

    //! Distance from the attractor \f$ r(L)=p/(1+f\cos L+g\sin L) \f$.
    real_type radius_by_L   ( real_type L ) const;
    //! Derivative \f$ dr/dL \f$ of the distance with respect to the true longitude.
    real_type radius_by_L_D ( real_type L ) const;
    //! Second derivative \f$ d^2r/dL^2 \f$ of the distance with respect to the true longitude.
    real_type radius_by_L_DD( real_type L ) const;

    //! Specific orbital energy \f$ -\mu/(2a) \f$.
    real_type orbit_energy() const;
    //! @}

    //! \name Frames and change of representation
    //! Frames are returned as 3x3 matrices `M[row][col]` whose **rows** are the
    //! components, in the inertial frame, of the unit vectors of the frame
    //! (so `M` maps inertial components into frame components).
    //! @{

    //! Unit vector normal to the orbital plane (direction of the angular momentum, \f$ \hat{w} \f$ of equinoctial_to_reference()).
    void normal( real_type N[3] ) const; // normale al piano dell'ellisse
    //!
    //! Local frame (RTN) attached to the body at the true longitude `L`:
    //! row 0 = radial unit vector \f$ \hat{r} \f$ (from the attractor to the body),
    //! row 2 = angular momentum unit vector \f$ \hat{n}=\hat{r}\times\hat{v}/\|\hat{r}\times\hat{v}\| \f$,
    //! row 1 = \f$ \hat{n}\times\hat{r} \f$ (transversal unit vector).
    //! The inverse of `M` is its transpose.
    //! \note The original comment in the source describes the vectors as columns and with
    //!       different orientation; the description above is what the code computes.
    //!
    void local_frame_by_L( real_type L, real_type M[3][3] ) const; // terna solidare al satellite
    //! Local frame (RTN) at time `t`, see local_frame_by_L().
    void local_frame( real_type t, real_type M[3][3] ) const; // terna solidare al satellite
    //!
    //! Equinoctial frame of the orbit: rows \f$ \hat{f},\hat{g},\hat{w} \f$ of
    //! equinoctial_to_reference() (\f$ \hat{w} \f$ = normal to the orbital plane).
    //! \note The source comment calls them "columns"; the matrix is stored by rows.
    //!
    void ellipse_frame( real_type M[3][3] ) const; // terna del piano dell'ellisse

    //! Switch to the retrograde representation (the same physical orbit):
    //! \f$ f,g,h,k \f$ and \f$ L_0 \f$ are recomputed, the Keplerian elements, \f$ M_0 \f$
    //! and \f$ \theta_0 \f$ are unchanged.  Singular for \f$ i=0 \f$ (\f$ h,k\to\infty \f$).
    void make_retrograde();
    //! Switch to the prograde representation (the same physical orbit); singular for \f$ i=\pi \f$.
    void make_not_retrograde();
    //! @}

    //! \name Gradients and Jacobians with respect to the equinoctial elements
    //! All gradients are taken with respect to the six variables
    //! \f$ (p,f,g,h,k,L_0) \f$ (in this order) where \f$ L_0 \f$ is the true
    //! longitude at the epoch (the mean motion depends on \f$ p,f,g \f$ only).
    //! The result is written into `grad[6]` (or a 3x6 matrix for Jacobians).
    //! @{

    //! Gradient of \f$ \theta_0=L_0-{\rm atan2}(g,f) \f$ with respect to \f$ (p,f,g,h,k,L_0) \f$.
    void theta0_EQ_gradient( real_type grad[6] ) const;
    //! Gradient of the mean anomaly at the epoch \f$ M_0(\theta_0,e) \f$ with respect to \f$ (p,f,g,h,k,L_0) \f$.
    void M0_EQ_gradient( real_type grad[6] ) const;

    //! Eccentric anomaly \f$ E_0 \f$ at the epoch (elliptic orbits).
    real_type
    E0_angle() const {
      real_type E_values[4];
      mean_anomaly_to_E( m_M0, E_values, 0 );
      return E_values[0];
    }
    //! Returns \f$ E_0 \f$ and its gradient with respect to \f$ (p,f,g,h,k,L_0) \f$ (elliptic orbits).
    real_type E0_EQ_gradient( real_type grad[6] ) const;

    //! Hyperbolic anomaly \f$ H_0 \f$ at the epoch (hyperbolic orbits).
    real_type
    H0_angle() const {
      real_type H_values[4];
      mean_anomaly_to_H( m_M0, H_values, 0 );
      return H_values[0];
    }
    //! Returns \f$ H_0 \f$ and its gradient with respect to \f$ (p,f,g,h,k,L_0) \f$ (hyperbolic orbits).
    real_type H0_EQ_gradient( real_type grad[6] ) const;

    //! Eccentric anomaly \f$ E(t) \f$ at time `t` (elliptic orbits).
    real_type
    E_angle( real_type t ) const {
      real_type E_values[4];
      mean_anomaly_to_E( mean_anomaly( t ), E_values, 0 );
      return E_values[0];
    }
    //! Returns \f$ E(t) \f$ and its gradient with respect to \f$ (p,f,g,h,k,L_0) \f$ (elliptic orbits).
    real_type E_EQ_gradient( real_type t, real_type grad[6] ) const;

    //! Hyperbolic anomaly \f$ H(t) \f$ at time `t` (hyperbolic orbits).
    real_type
    H_angle( real_type t ) const {
      real_type H_values[4];
      mean_anomaly_to_H( mean_anomaly( t ), H_values, 0 );
      return H_values[0];
    }
    //! Returns \f$ H(t) \f$ and its gradient with respect to \f$ (p,f,g,h,k,L_0) \f$ (hyperbolic orbits).
    real_type H_EQ_gradient( real_type t, real_type grad[6] ) const;

    /*!
     * Compute the gradient of L(t;p,f,g,h,k,L0) as a function of
     * equinoctial coordinates (analytic). Returns L(t).
     */
    real_type L_orbital_EQ_gradient( real_type t, real_type grad[6] ) const;

    //! Gradient of the distance \f$ r(t) \f$ with respect to \f$ (p,f,g,h,k,L_0) \f$ (total derivative, includes the dependence of \f$ L(t) \f$ on the elements).
    void radius_EQ_gradient( real_type t, real_type grad[6] ) const;

    //! Gradient of the speed \f$ |\mathbf{v}(t)| \f$ with respect to \f$ (p,f,g,h,k,L_0) \f$ (total derivative).
    void absolute_velocity_EQ_gradient( real_type t, real_type grad[6] ) const;

    /*!
     * Compute the Jacobian of P(p,f,g,h,k,L(t0)) as a function of
     * equinoctial coordinates.
     */

    //! Jacobian \f$ \partial\mathbf{r}/\partial(p,f,g,h,k,L) \f$ of the position (3x6) evaluated at the fixed true longitude `L0` (last column: derivative with respect to the angle `L0` itself).
    void position0_EQ_jacobian( real_type JP[3][6], real_type L0 ) const;
    //! Jacobian \f$ \partial\mathbf{v}/\partial(p,f,g,h,k,L) \f$ of the velocity (3x6) evaluated at the fixed true longitude `L0`.
    void velocity0_EQ_jacobian( real_type JV[3][6], real_type L0 ) const;

    // must be checked
    //! Total Jacobian of the position \f$ \mathbf{r}(t) \f$ (3x6) with respect to \f$ (p,f,g,h,k,L_0) \f$, composing position0_EQ_jacobian() with L_orbital_EQ_gradient().
    void position_EQ_jacobian( real_type t, real_type JP[3][6] ) const;
    //! Total Jacobian of the velocity \f$ \mathbf{v}(t) \f$ (3x6) with respect to \f$ (p,f,g,h,k,L_0) \f$.
    void velocity_EQ_jacobian( real_type t, real_type JV[3][6] ) const;

    //! Finite-difference version (central differences on re-setup copies) of position_EQ_jacobian(), for testing.
    void position_EQ_jacobian_FD( real_type t, real_type JP[3][6] ) const;
    //! Finite-difference version of velocity_EQ_jacobian(), for testing.
    void velocity_EQ_jacobian_FD( real_type t, real_type JV[3][6] ) const;
    //! @}

  };

  //!
  //! Lambert targeter for ballistic flights: velocities at the end points of the
  //! conic that goes from `R1` to `R2` in the time `tf_in` around an attractor
  //! of gravitational parameter `muC` (Izzo's algorithm; if it fails the
  //! more robust Lancaster-Blanchard-Gooding algorithm,
  //! Lambert_Lancaster_Blanchard(), is called).
  //!
  //! The algorithm describes the generic orbit through the variable
  //! \f$ x=\log(1+\cos(\alpha/2)) \f$ (\f$ x=\tan(\cos(\alpha/2)\pi/2) \f$ for
  //! multiple revolutions), which makes the time-of-flight curve defined on the
  //! whole real axis and almost a straight line.  The velocities are
  //! evaluated in a way that is not singular for transfer angles near
  //! \f$ \pi \f$.  When the transfer angle is exactly \f$ \pi \f$ the
  //! plane of the orbit is not determined.
  //!
  //! By default the short-way solution is computed; the long way is selected by a
  //! negative `tf_in`.  For \f$ |m|>0 \f$ there are generally two solutions: the
  //! right branch is returned by default, the left branch is selected by a
  //! negative `m_in`.
  //!
  //! \param[in]  R1    position at departure
  //! \param[in]  R2    position at arrival
  //! \param[in]  tf_in time of flight (its sign selects the long way if negative)
  //! \param[in]  m_in  number of complete revolutions (its sign selects the left branch if negative)
  //! \param[in]  muC   gravitational parameter of the central body
  //! \param[out] V1    velocity at `R1`
  //! \param[out] V2    velocity at `R2`
  //! \return exit flag: `+1` success; `-1` the problem has no solution; `-2` both
  //!         algorithms failed (should not happen for well-posed problems).
  //!
  //! Units are arbitrary but consistent (e.g. km, s, km^3/s^2).
  //!
  //! \par References
  //!  - D. Izzo, ESA Advanced Concepts Team, code in MGA.M
  //!    (http://www.esa.int/gsp/ACT/inf/op/globopt.htm).
  //!  - E.R. Lancaster, R.C. Blanchard, *A unified form of Lambert's theorem*,
  //!    NASA TN D-5368, 1969.
  //!  - R.H. Gooding, *A procedure for the solution of Lambert's orbital
  //!    boundary-value problem*, Celestial Mechanics and Dynamical Astronomy 48:145-165, 1990.
  //!
  integer
  Lambert(
    dvec3_t const & R1,
    dvec3_t const & R2,
    real_type       tf_in, // tempo di volo
    integer         m_in,  // numero di rivoluzioni
    real_type       muC,
    dvec3_t &       V1,
    dvec3_t &       V2
  );

  //!
  //! Lambert targeter of Lancaster and Blanchard (1969) with the initial
  //! values and improvements of Gooding (1990).  Very reliable and moderately
  //! fast for both simple and complicated cases; same arguments, sign
  //! conventions (negative `tf_in` = long way, negative `m_in` = left branch)
  //! and return value as Lambert().
  //!
  //! \param[in]  r1vec  position at departure
  //! \param[in]  r2vec  position at arrival
  //! \param[in]  tf_in  time of flight (negative selects the long way)
  //! \param[in]  m_in   number of complete revolutions (negative selects the left branch)
  //! \param[in]  muC    gravitational parameter of the central body
  //! \param[out] V1     velocity at `r1vec`
  //! \param[out] V2     velocity at `r2vec`
  //! \return `+1` success, `-1` no solution, `-2` the iteration did not converge
  //!
  //! \par References
  //!  - E.R. Lancaster, R.C. Blanchard, *A unified form of Lambert's theorem*, NASA TN D-5368, 1969.
  //!  - R.H. Gooding, *A procedure for the solution of Lambert's orbital boundary-value
  //!    problem*, Celestial Mechanics and Dynamical Astronomy 48:145-165, 1990.
  //!
  integer
  Lambert_Lancaster_Blanchard(
    dvec3_t const & r1vec,
    dvec3_t const & r2vec,
    real_type       tf_in,
    integer         m_in,
    real_type       muC,
    dvec3_t &       V1,
    dvec3_t &       V2
  );

  //!
  //! Minimum and maximum distance from the central body along a Lambert
  //! transfer arc.  The eccentricity vector is computed from `r1vec` and
  //! `V1`; for \f$ m>0 \f$ both apses are traversed, otherwise the true
  //! anomalies of the end points decide whether the periapsis and/or the
  //! apoapsis are crossed.  The default values are \f$ \min(r_1,r_2) \f$ and
  //! \f$ \max(r_1,r_2) \f$.
  //!
  //! \param[in]  r1vec            position at departure
  //! \param[in]  r1               \f$ \|r_1\| \f$
  //! \param[in]  r2vec            position at arrival
  //! \param[in]  r2               \f$ \|r_2\| \f$
  //! \param[in]  dth              turn angle (rad); \f$ |dth|>\pi \f$ means that the long way was used
  //! \param[in]  a                semi-major axis of the transfer orbit
  //! \param[in]  V1               velocity at `r1vec`
  //! \param[in]  V2               velocity at `r2vec`
  //! \param[in]  m                number of complete revolutions
  //! \param[in]  muC              gravitational parameter of the central body
  //! \param[out] minimum_distance minimum distance from the central body
  //! \param[out] maximum_distance maximum distance (`+infinity` when the apoapsis is the bound of a parabolic or hyperbolic arc)
  //!
  void
  Lambert_minmax_distances(
    dvec3_t const & r1vec,
    real_type       r1,
    dvec3_t const & r2vec,
    real_type       r2,
    real_type       dth,
    real_type       a,
    dvec3_t const & V1,
    dvec3_t const & V2,
    integer         m,
    real_type       muC,
    real_type &     minimum_distance,
    real_type &     maximum_distance
  );

  //!
  //! Check the consistency of equinoctial elements and true longitude:
  //! \f$ p>0 \f$, \f$ h^2+k^2<1 \f$ and, for hyperbolic orbits (\f$ e>1 \f$),
  //! that \f$ L \f$ is on the branch actually travelled, i.e.
  //! \f$ |\theta|<\arccos(-1/e) \f$ with \f$ \theta=L-{\rm atan2}(g,f) \f$ reduced
  //! to \f$ [-\pi,\pi] \f$.
  //! \return `true` if the elements are consistent
  //!
  bool
  check_EQ_for_consistency(
    real_type p,
    real_type f,
    real_type g,
    real_type h,
    real_type k,
    real_type L
  );

  //! Same as above with the elements packed in an Equinoctial struct (`L0` is the true longitude).
  inline
  bool
  check_EQ_for_consistency( Equinoctial const & EQ, real_type L0 ) {
    return check_EQ_for_consistency( EQ.p, EQ.f, EQ.g, EQ.h, EQ.k, L0 );
  }

  //!
  //! Optional extra output of minimum_DeltaV(): description of the optimal
  //! transfer orbit.
  //!
  struct minimum_DeltaV_extra {
    bool      long_path{false};   //!< `true` if the minimum is on the "long path"
    bool      left_branch{false}; //!< `true` if the minimum is on the "left branch"
    real_type optimal_travel_time{0}; //!< time of flight of the optimal transfer
    real_type period{0};          //!< period of the transfer orbit
    dvec3_t   W1{dvec3_t::Zero()};//!< velocity of the transfer orbit at `R1` (the first impulse is \f$ V_1-W_1 \f$)
    dvec3_t   W2{dvec3_t::Zero()};//!< velocity of the transfer orbit at `R2` (the second impulse is \f$ V_2-W_2 \f$)
  };

  //!
  //! Minimum of \f$ \|\Delta V_1\|+\|\Delta V_2\| \f$ over all the two-impulse
  //! transfers (free time of flight) from the state \f$ (R_1,V_1) \f$ on the
  //! departure orbit to the state \f$ (R_2,V_2) \f$ on the arrival orbit, i.e.
  //! over all the conic arcs through \f$ R_1 \f$ and \f$ R_2 \f$.  The
  //! stationarity condition is reduced to a polynomial of degree 8 in the
  //! component \f$ \omega_c \f$ of the transfer velocity along the chord
  //! \f$ R_2-R_1 \f$, whose real roots are found with a Sturm sequence;
  //! the minima are selected by the sign of the second derivative.
  //!
  //! \param[in]  mu      gravitational parameter of the attractor
  //! \param[in]  R1      position on the departure orbit
  //! \param[in]  V1      velocity on the departure orbit
  //! \param[in]  R2      position on the arrival orbit
  //! \param[in]  V2      velocity on the arrival orbit
  //! \param[out] DeltaV1 magnitude of the first impulse (written only if a minimum is found)
  //! \param[out] DeltaV2 magnitude of the second impulse (written only if a minimum is found)
  //! \param[out] extra   if not null, description of the optimal transfer orbit
  //! \return the minimum of \f$ \|\Delta V_1\|+\|\Delta V_2\| \f$ (velocity unit
  //!         of the input), `+infinity` if no minimum is found
  //!
  //! \par Reference
  //! G. Zhang, D. Zhou, D. Mortari, *Optimal two-impulse rendezvous using
  //! constrained multiple-revolution Lambert solutions*, Celestial Mechanics
  //! and Dynamical Astronomy 110:305-317, 2011.
  //!
  real_type
  minimum_DeltaV(
    real_type       mu,
    dvec3_t const & R1,
    dvec3_t const & V1,
    dvec3_t const & R2,
    dvec3_t const & V2,
    real_type     & DeltaV1,
    real_type     & DeltaV2,
    minimum_DeltaV_extra * extra = nullptr
  );

  //!
  //! Minimum of \f$ \|\Delta V_1\|^2+\|\Delta V_2\|^2 \f$ over the two-impulse
  //! transfers between \f$ (R_1,V_1) \f$ and \f$ (R_2,V_2) \f$: the
  //! stationarity condition is a quartic with a closed-form solution.
  //! Arguments as in minimum_DeltaV() (without the `extra` output).
  //!
  //! \param[in]  mu      gravitational parameter of the attractor
  //! \param[in]  R1      position on the departure orbit
  //! \param[in]  V1      velocity on the departure orbit
  //! \param[in]  R2      position on the arrival orbit
  //! \param[in]  V2      velocity on the arrival orbit
  //! \param[out] DeltaV1 magnitude \f$ \|\Delta V_1\| \f$ at the minimum
  //! \param[out] DeltaV2 magnitude \f$ \|\Delta V_2\| \f$ at the minimum
  //! \return the minimum of \f$ \|\Delta V_1\|^2+\|\Delta V_2\|^2 \f$ (square of
  //!         the velocity unit), `+infinity` if no minimum is found
  //!
  //! \par Reference
  //! M. Avendaño, D. Mortari, *A closed-form solution to the minimum
  //! \f$ \Delta V^2 \f$ Lambert's problem*, Celestial Mechanics and
  //! Dynamical Astronomy 106:25-37, 2010.
  //!
  real_type
  minimum_DeltaV2(
    real_type       mu,
    dvec3_t const & R1,
    dvec3_t const & V1,
    dvec3_t const & R2,
    dvec3_t const & V2,
    real_type     & DeltaV1,
    real_type     & DeltaV2
  );

  //!
  //! \class minimum_DeltaV_trip
  //!
  //! A two-impulse transfer between two bodies (see Astro): departure and
  //! arrival times, positions, velocities of the bodies (`V1`, `V2`) and of the
  //! transfer orbit (`W1`, `W2`), and the corresponding impulses
  //! \f$ \Delta V_1=\|V_1-W_1\| \f$, \f$ \Delta V_2=\|V_2-W_2\| \f$.
  //!
  class minimum_DeltaV_trip {
  public:
    real_type t_begin{0}; //!< departure time
    real_type t_end{0};   //!< arrival time
    dvec3_t   P1{dvec3_t::Zero()}; //!< position of the departure body at `t_begin`
    dvec3_t   V1{dvec3_t::Zero()}; //!< velocity of the departure body at `t_begin`
    dvec3_t   W1{dvec3_t::Zero()}; //!< velocity of the transfer orbit at departure
    dvec3_t   P2{dvec3_t::Zero()}; //!< position of the arrival body at `t_end`
    dvec3_t   V2{dvec3_t::Zero()}; //!< velocity of the arrival body at `t_end`
    dvec3_t   W2{dvec3_t::Zero()}; //!< velocity of the transfer orbit at arrival
    real_type DeltaV1{0}; //!< first impulse magnitude \f$ \|V_1-W_1\| \f$
    real_type DeltaV2{0}; //!< second impulse magnitude \f$ \|V_2-W_2\| \f$

    //! Default constructor: all zero.
    minimum_DeltaV_trip() = default;

    //! Build the trip from the states; the impulses are computed from `_V1`, `_W1`, `_V2`, `_W2`.
    explicit
    minimum_DeltaV_trip(
      real_type       t1,
      dvec3_t const & _P1,
      dvec3_t const & _V1,
      dvec3_t const & _W1,
      real_type       t2,
      dvec3_t const & _P2,
      dvec3_t const & _V2,
      dvec3_t const & _W2
    )
    : t_begin(t1)
    , t_end(t2)
    , P1(_P1), V1(_V1), W1(_W1)
    , P2(_P2), V2(_V2), W2(_W2)
    , DeltaV1( (_V1-_W1).norm() )
    , DeltaV2( (_V2-_W2).norm() )
    {}

    //! Total cost \f$ \Delta V_1+\Delta V_2 \f$.
    [[nodiscard]] real_type DeltaV() const { return DeltaV1+DeltaV2; }
  };

  //! two trips are "equal" when departure and arrival differ less than 0.1 days
  inline
  bool
  operator == ( minimum_DeltaV_trip const & A,  minimum_DeltaV_trip const & B ) {
    return std::abs( A.t_begin-B.t_begin ) < 0.1 && std::abs( A.t_end-B.t_end ) < 0.1;
  }

  //!
  //! Best transfers between two bodies in a time window: the cost
  //! \f$ \Delta V(t_1,t_2) \f$ of the zero-revolution Lambert transfer leaving
  //! `a_from` at \f$ t_1 \f$ and reaching `a_to` at \f$ t_2 \f$ is tabulated on a
  //! grid of step about `delta_t`; every local minimum of the table is refined
  //! with a Hooke-Jeeves pattern search.  Duplicates closer than `day_equal` are
  //! removed and the result is sorted by arrival, then departure time.
  //!
  //! \param[in]  who             `-1` minimize the first impulse \f$ \Delta V_1 \f$, `+1` minimize the
  //!                              final one \f$ \Delta V_2 \f$, `0` minimize \f$ \Delta V_1+\Delta V_2 \f$
  //! \param[in]  t_begin         initial time of the window
  //! \param[in]  t_end           final time of the window
  //! \param[in]  delta_t         initial granularity of the search
  //! \param[in]  a_from          departure body (planet/asteroid)
  //! \param[in]  a_to            arrival body (planet/asteroid)
  //! \param[out] trips           list of the minimal \f$ \Delta V \f$ trips
  //! \param[in]  max_accepted_DV trips costing more than this are discarded
  //! \param[in]  day_tolerance   tolerance (time) of the pattern search
  //! \param[in]  day_equal       two trips closer than this in both departure and arrival time are duplicates
  //! \param[in]  max_subiter     maximum number of pattern-search iterations
  //!
  void
  minimum_DeltaV(
    integer                       who,
    real_type                     t_begin,
    real_type                     t_end,
    real_type                     delta_t,
    Astro const                 & a_from,
    Astro const                 & a_to,
    vector<minimum_DeltaV_trip> & trips,
    real_type                     max_accepted_DV,
    real_type                     day_tolerance,
    real_type                     day_equal,
    integer                       max_subiter
  );

  //!
  //! \class DV_collect
  //!
  //! A candidate minimum of the \f$ \Delta V \f$ as function of the true
  //! longitudes of departure and arrival, collected by global_minimum_DeltaV().
  //!
  class DV_collect {
  public:
    real_type DV{0};     //!< value of the \f$ \Delta V \f$ (or \f$ \Delta V^2 \f$) at the minimum
    real_type L_from{0}; //!< true longitude (rad) on the departure orbit
    real_type L_to{0};   //!< true longitude (rad) on the arrival orbit

    //! Build the candidate from the value and the two true longitudes.
    explicit
    DV_collect( real_type _DV, real_type _L_from, real_type _L_to )
    : DV(_DV), L_from(_L_from), L_to(_L_to) {}

    //! Default constructor: all zero.
    DV_collect() = default;
  };

  //!
  //! Global minima of the \f$ \Delta V \f$ (as computed by minimum_DeltaV())
  //! as function of the true longitudes \f$ (L_{from},L_{to}) \f$ of the
  //! departure and arrival orbits, independently of the time: a table of
  //! `TABLE_SIZE` x `TABLE_SIZE` values is computed, its local minima are
  //! refined with a Hooke-Jeeves pattern search and duplicates (longitudes
  //! closer than 5 degrees modulo \f$ 2\pi \f$) are removed.
  //!
  //! \param[in]  a_from      departure body (planet/asteroid)
  //! \param[in]  a_to        arrival body (planet/asteroid)
  //! \param[out] v_DV        local minima, sorted by increasing \f$ \Delta V \f$
  //! \param[in]  TABLE_SIZE  number of grid points per orbit
  //! \param[in]  HJ_max_iter maximum number of pattern-search iterations
  //! \param[in]  console     optional console for the solver messages (may be null)
  //!
  void
  global_minimum_DeltaV(
    Astro const        & a_from,
    Astro const        & a_to,
    vector<DV_collect> & v_DV,
    integer              TABLE_SIZE,
    integer              HJ_max_iter,
    Utils::Console     * console
  );

  //!
  //! Convert the minima of global_minimum_DeltaV() (angles) into trips (times):
  //! for each candidate with \f$ \Delta V \f$ below `max_accepted_DV` and for
  //! each pair of passages of the two bodies on the candidate longitudes in
  //! \f$ [t_{begin},t_{end}] \f$, the departure and arrival times are refined by a
  //! pattern search on the cost of the zero-revolution Lambert transfer.
  //! The trips are sorted by \f$ \Delta V \f$ and duplicates (closer than a
  //! hundredth of the period of `a_from`) are removed.
  //!
  //! \param[in]  a_from          departure body
  //! \param[in]  a_to            arrival body
  //! \param[in]  t_begin         initial time of the window
  //! \param[in]  t_end           final time of the window
  //! \param[in]  t_tolerance     tolerance (time) of the pattern search
  //! \param[in]  max_accepted_DV trips costing more than this are discarded
  //! \param[in]  TABLE_SIZE      number of grid points per orbit
  //! \param[in]  HJ_max_iter     maximum number of pattern-search iterations
  //! \param[out] trips           list of the best trips
  //! \param[in]  console         optional console (may be null)
  //!
  void
  global_minimum_DeltaV(
    Astro const                 & a_from,
    Astro const                 & a_to,
    real_type                     t_begin,
    real_type                     t_end,
    real_type                     t_tolerance,
    real_type                     max_accepted_DV,
    integer                       TABLE_SIZE,
    integer                       HJ_max_iter,
    vector<minimum_DeltaV_trip> & trips,
    Utils::Console              * console
  );

  //! As global_minimum_DeltaV() but minimizing \f$ \Delta V_1^2+\Delta V_2^2 \f$
  //! (the cost of minimum_DeltaV2()); `DV_collect::DV` is the sum of squares.
  void
  global_minimum_DeltaV2(
    Astro const        & a_from,
    Astro const        & a_to,
    vector<DV_collect> & v_DV,
    integer              TABLE_SIZE,
    integer              HJ_max_iter,
    Utils::Console     * console
  );

  //! As the time version of global_minimum_DeltaV(), with the candidate
  //! longitudes taken from global_minimum_DeltaV2(); the times are then refined
  //! and the trips ranked by the cost \f$ \Delta V_1+\Delta V_2 \f$ of the
  //! zero-revolution Lambert transfer (the squared cost is used only to select the candidates).
  void
  global_minimum_DeltaV2(
    Astro const                 & a_from,
    Astro const                 & a_to,
    real_type                     t_begin,
    real_type                     t_end,
    real_type                     t_tolerance,
    real_type                     max_accepted_DV,
    integer                       TABLE_SIZE,
    integer                       HJ_max_iter,
    vector<minimum_DeltaV_trip> & trips,
    Utils::Console              * console
  );

  //!
  //! Orbital similarity function of Southworth and Hawkins type (see T.J. Jopek,
  //! *Remarks on the meteor orbital similarity D-criterion*, Icarus 106:603-607, 1993)
  //! between the orbits of `a` and `b`; it returns the **square** of the distance,
  //! \f[
  //!   D^2 = (e_b-e_a)^2+(a_b-a_a)^2+\left(2\sin\frac{I_{ba}}{2}\right)^2+\left(\frac{e_a+e_b}{2}\,2\sin\frac{\Pi_{ba}}{2}\right)^2
  //! \f]
  //! where \f$ I_{ba} \f$ is the angle between the orbital planes and
  //! \f$ \Pi_{ba} \f$ the angle between the apsidal lines (here the semi-major
  //! axes difference replaces the perihelion distance of the original criterion;
  //! the plane term is the standard \f$ (2\sin(I_{ba}/2))^2 =
  //! (2\sin\frac{\Delta i}{2})^2+\sin i_a\sin i_b(2\sin\frac{\Delta\Omega}{2})^2 \f$,
  //! stored in the source in the variable `sin2_I_ba`).
  //! \return \f$ D^2 \f$ (dimensionless if the semi-major axes are)
  //!
  real_type
  D_SH_similarity( Astro const & a, Astro const & b );

  //! \name Generic (autodiff-ready) position, velocity, radius and speed from the elements
  //! `astro_<q>__xo_def` are function templates evaluating the closed-form
  //! expressions of the Cartesian position
  //! (`astro_x_position__xo_def`, `astro_y_position__xo_def`, `astro_z_position__xo_def`),
  //! velocity (`astro_x_velocity__xo_def`, ...), distance (`astro_ray__xo_def`) and speed
  //! (`astro_vel__xo_def`) as functions of the equinoctial elements `p,f,g,h,k`,
  //! the true longitude `L`, \f$ \mu \f$ (`muS`, velocity and speed only) and the
  //! retrograde factor \f$ I=\pm1 \f$ (`retrograde`, a real number, `+1` prograde, `-1` retrograde).
  //! The type `T` can be `real_type` or an autodiff dual number: the same code gives the
  //! value and its derivatives.  Expressions are the same as in the equinoctial_to_* functions.
  //! @{

  //! Template of the closed-form \f$ x \f$ coordinate of the position, see the group description.
  template <typename T>
  inline
  T
  astro_x_position__xo_def( T p, T f, T g, T h, T k, T L, real_type retrograde ) {
    auto t1 = h * h;
    auto t2 = k * k;
    auto t4 = cos(L);
    auto t7 = sin(L);
    return 1.0 / (t1 + t2 + 1) / (t4 * f + t7 * g + 1) * (t4 * (t1 - t2 + 1) + 2 * t7 * k * retrograde * h) * p;
  }

  //! \f$ y \f$ coordinate of the position (generic type `T`), see astro_x_position__xo_def().
  template <typename T>
  inline
  T
  astro_y_position__xo_def( T p, T f, T g, T h, T k, T L, real_type retrograde ) {
    auto t1   = h * h;
    auto t2   = k * k;
    auto t5   = sin(L);
    auto t8   = cos(L);
    return -1.0 / (t1 + t2 + 1) / (t5 * g + t8 * f + 1) * (t5 * (t1 - t2 - 1) * retrograde - 2 * t8 * k * h) * p;
  }

  //! \f$ z \f$ coordinate of the position (generic type `T`), see astro_x_position__xo_def().
  template <typename T>
  inline
  T
  astro_z_position__xo_def( T p, T f, T g, T h, T k, T L, real_type retrograde ) {
    auto t2   = cos(L);
    auto t4   = sin(L);
    auto t12  = h * h;
    auto t13  = k * k;
    return 2 / (t12 + t13 + 1) / (t2 * f + t4 * g + 1) * (-t2 * k * retrograde + t4 * h) * p;
  }

  //! \f$ v_x \f$ component of the velocity (generic type `T`), see astro_x_position__xo_def().
  template <typename T>
  inline
  T
  astro_x_velocity__xo_def( T p, T f, T g, T h, T k, T L, real_type muS, real_type retrograde ) {
    auto t1   = h * h;
    auto t2   = k * k;
    auto t4   = sin(L);
    auto t7   = cos(L);
    auto t18  = sqrt(p);
    auto t21  = sqrt(muS);
    return -1.0 / (t1 + t2 + 1) * t21 / t18 * (t4 * (t1 - t2 + 1) - 2 * t7 * k * retrograde * h - 2 * f * h * k * retrograde + t1 * g - t2 * g + g);
  }

  //! \f$ v_y \f$ component of the velocity (generic type `T`), see astro_x_position__xo_def().
  template <typename T>
  inline
  T
  astro_y_velocity__xo_def( T p, T f, T g, T h, T k, T L, real_type muS, real_type retrograde ) {
    auto t1   = sqrt(p);
    auto t3   = sqrt(muS);
    auto t5   = h * h;
    auto t6   = k * k;
    auto t7   = t5 - t6 - 1;
    auto t9   = cos(L);
    auto t13  = sin(L);
    return -2 / (t5 + t6 + 1) * (t9 * t7 * retrograde / 2 + t13 * k * h + retrograde * t7 * f / 2 + g * h * k) * t3 / t1;
  }

  //! \f$ v_z \f$ component of the velocity (generic type `T`), see astro_x_position__xo_def().
  template <typename T>
  inline
  T
  astro_z_velocity__xo_def( T p, T f, T g, T h, T k, T L, real_type muS, real_type retrograde ) {
    auto t1   = sqrt(muS);
    auto t3   = sin(L);
    auto t7   = cos(L);
    auto t12  = sqrt(p);
    auto t14  = h * h;
    auto t15  = k * k;
    return 2 / (t14 + t15 + 1) / t12 * (t3 * k * retrograde + g * k * retrograde + t7 * h + f * h) * t1;
  }

  //! Distance \f$ r=p/(1+f\cos L+g\sin L) \f$ (generic type `T`), see astro_x_position__xo_def().
  template <typename T>
  inline
  T
  astro_ray__xo_def( T p, T f, T g, T L ) {
    auto t1   = cos(L);
    auto t3   = sin(L);
    return 1.0 / (t1 * f + t3 * g + 1) * p;
  }

  //! Speed \f$ \sqrt{\mu(1+f^2+g^2+2f\cos L+2g\sin L)/p} \f$ (generic type `T`), see astro_x_position__xo_def().
  template <typename T>
  inline
  T
  astro_vel__xo_def( T p, T f, T g, T L, real_type muS ) {
    auto t1   = cos(L);
    auto t5   = sin(L);
    return sqrt(1.0 / p * ((2 * t1 + f) * f + (2 * t5 + g) * g + 1) * muS);
  }

  //! @}

  //! \name Overloads of the position and velocity functions for real and dual types
  //! `astro_{x,y,z}_{position,velocity}__xo` evaluate the corresponding
  //! `astro_*__xo_def` template for `real_type`, `autodiff::dual1st` and
  //! `autodiff::dual2nd` (the dual overloads give the derivatives with respect to
  //! the arguments that were seeded).  The first-order and second-order partial
  //! derivatives in closed form are the `astro_*__xo_D_*` functions below.
  //! @{

  //! \f$ x \f$ coordinate of the position from the elements (real version).
  inline
  real_type
  astro_x_position__xo( real_type const p, real_type const f, real_type const g, real_type const h, real_type const k, real_type const L, real_type const retrograde ) {
    return astro_x_position__xo_def<real_type>( p, f, g, h, k, L, retrograde );
  }

  //! \f$ x \f$ coordinate of the position from the elements (`autodiff::dual1st` version).
  inline
  autodiff::dual1st
  astro_x_position__xo( autodiff::dual1st const & p, autodiff::dual1st const & f, autodiff::dual1st const & g, autodiff::dual1st const & h, autodiff::dual1st const & k, autodiff::dual1st const & L, real_type const retrograde ) {
    return astro_x_position__xo_def<autodiff::dual1st>( p, f, g, h, k, L, retrograde );
  }

  //! \f$ x \f$ coordinate of the position from the elements (`autodiff::dual2nd` version).
  inline
  autodiff::dual2nd
  astro_x_position__xo( autodiff::dual2nd const & p, autodiff::dual2nd const & f, autodiff::dual2nd const & g, autodiff::dual2nd const & h, autodiff::dual2nd const & k, autodiff::dual2nd const & L, real_type const retrograde ) {
    return astro_x_position__xo_def<autodiff::dual2nd>( p, f, g, h, k, L, retrograde );
  }

  //! \f$ y \f$ coordinate of the position from the elements (real version).
  inline
  real_type
  astro_y_position__xo( real_type const p, real_type const f, real_type const g, real_type const h, real_type const k, real_type const L, real_type const retrograde ) {
    return astro_y_position__xo_def<real_type>( p, f, g, h, k, L, retrograde );
  }

  //! \f$ y \f$ coordinate of the position from the elements (`autodiff::dual1st` version).
  inline
  autodiff::dual1st
  astro_y_position__xo( autodiff::dual1st const & p, autodiff::dual1st const & f, autodiff::dual1st const & g, autodiff::dual1st const & h, autodiff::dual1st const & k, autodiff::dual1st const & L, real_type const retrograde ) {
    return astro_y_position__xo_def<autodiff::dual1st>( p, f, g, h, k, L, retrograde );
  }

  //! \f$ y \f$ coordinate of the position from the elements (`autodiff::dual2nd` version).
  inline
  autodiff::dual2nd
  astro_y_position__xo( autodiff::dual2nd const & p, autodiff::dual2nd const & f, autodiff::dual2nd const & g, autodiff::dual2nd const & h, autodiff::dual2nd const & k, autodiff::dual2nd const & L, real_type const retrograde ) {
    return astro_y_position__xo_def<autodiff::dual2nd>( p, f, g, h, k, L, retrograde );
  }

  //! \f$ z \f$ coordinate of the position from the elements (real version).
  inline
  real_type
  astro_z_position__xo( real_type const p, real_type const f, real_type const g, real_type const h, real_type const k, real_type const L, real_type const retrograde ) {
    return astro_z_position__xo_def<real_type>( p, f, g, h, k, L, retrograde );
  }

  //! \f$ z \f$ coordinate of the position from the elements (`autodiff::dual1st` version).
  inline
  autodiff::dual1st
  astro_z_position__xo( autodiff::dual1st const & p, autodiff::dual1st const & f, autodiff::dual1st const & g, autodiff::dual1st const & h, autodiff::dual1st const & k, autodiff::dual1st const & L, real_type const retrograde ) {
    return astro_z_position__xo_def<autodiff::dual1st>( p, f, g, h, k, L, retrograde );
  }

  //! \f$ z \f$ coordinate of the position from the elements (`autodiff::dual2nd` version).
  inline
  autodiff::dual2nd
  astro_z_position__xo( autodiff::dual2nd const & p, autodiff::dual2nd const & f, autodiff::dual2nd const & g, autodiff::dual2nd const & h, autodiff::dual2nd const & k, autodiff::dual2nd const & L, real_type const retrograde ) {
    return astro_z_position__xo_def<autodiff::dual2nd>( p, f, g, h, k, L, retrograde );
  }

  //! \f$ v_x \f$ component of the velocity from the elements (real version).
  inline
  real_type
  astro_x_velocity__xo( real_type const p, real_type const f, real_type const g, real_type const h, real_type const k, real_type const L, real_type muS, real_type const retrograde ) {
    return astro_x_velocity__xo_def<real_type>( p, f, g, h, k, L, muS, retrograde );
  }

  //! \f$ v_x \f$ component of the velocity from the elements (`autodiff::dual1st` version).
  inline
  autodiff::dual1st
  astro_x_velocity__xo( autodiff::dual1st const & p, autodiff::dual1st const & f, autodiff::dual1st const & g, autodiff::dual1st const & h, autodiff::dual1st const & k, autodiff::dual1st const & L, real_type muS, real_type const retrograde ) {
    return astro_x_velocity__xo_def<autodiff::dual1st>( p, f, g, h, k, L, muS, retrograde );
  }

  //! \f$ v_x \f$ component of the velocity from the elements (`autodiff::dual2nd` version).
  inline
  autodiff::dual2nd
  astro_x_velocity__xo( autodiff::dual2nd const & p, autodiff::dual2nd const & f, autodiff::dual2nd const & g, autodiff::dual2nd const & h, autodiff::dual2nd const & k, autodiff::dual2nd const & L, real_type muS, real_type const retrograde ) {
    return astro_x_velocity__xo_def<autodiff::dual2nd>( p, f, g, h, k, L, muS, retrograde );
  }

  //! \f$ v_y \f$ component of the velocity from the elements (real version).
  inline
  real_type
  astro_y_velocity__xo( real_type const p, real_type const f, real_type const g, real_type const h, real_type const k, real_type const L, real_type muS, real_type const retrograde ) {
    return astro_y_velocity__xo_def<real_type>( p, f, g, h, k, L, muS, retrograde );
  }

  //! \f$ v_y \f$ component of the velocity from the elements (`autodiff::dual1st` version).
  inline
  autodiff::dual1st
  astro_y_velocity__xo( autodiff::dual1st const & p, autodiff::dual1st const & f, autodiff::dual1st const & g, autodiff::dual1st const & h, autodiff::dual1st const & k, autodiff::dual1st const & L, real_type muS, real_type const retrograde ) {
    return astro_y_velocity__xo_def<autodiff::dual1st>( p, f, g, h, k, L, muS, retrograde );
  }

  //! \f$ v_y \f$ component of the velocity from the elements (`autodiff::dual2nd` version).
  inline
  autodiff::dual2nd
  astro_y_velocity__xo( autodiff::dual2nd const & p, autodiff::dual2nd const & f, autodiff::dual2nd const & g, autodiff::dual2nd const & h, autodiff::dual2nd const & k, autodiff::dual2nd const & L, real_type muS, real_type const retrograde ) {
    return astro_y_velocity__xo_def<autodiff::dual2nd>( p, f, g, h, k, L, muS, retrograde );
  }

  //! \f$ v_z \f$ component of the velocity from the elements (real version).
  inline
  real_type
  astro_z_velocity__xo( real_type const p, real_type const f, real_type const g, real_type const h, real_type const k, real_type const L, real_type muS, real_type const retrograde ) {
    return astro_z_velocity__xo_def<real_type>( p, f, g, h, k, L, muS, retrograde );
  }

  //! \f$ v_z \f$ component of the velocity from the elements (`autodiff::dual1st` version).
  inline
  autodiff::dual1st
  astro_z_velocity__xo( autodiff::dual1st const & p, autodiff::dual1st const & f, autodiff::dual1st const & g, autodiff::dual1st const & h, autodiff::dual1st const & k, autodiff::dual1st const & L, real_type muS, real_type const retrograde ) {
    return astro_z_velocity__xo_def<autodiff::dual1st>( p, f, g, h, k, L, muS, retrograde );
  }

  //! \f$ v_z \f$ component of the velocity from the elements (`autodiff::dual2nd` version).
  inline
  autodiff::dual2nd
  astro_z_velocity__xo( autodiff::dual2nd const & p, autodiff::dual2nd const & f, autodiff::dual2nd const & g, autodiff::dual2nd const & h, autodiff::dual2nd const & k, autodiff::dual2nd const & L, real_type muS, real_type const retrograde ) {
    return astro_z_velocity__xo_def<autodiff::dual2nd>( p, f, g, h, k, L, muS, retrograde );
  }

  //! @}

  //real_type astro_x_position__xo       ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__retrograde );
  //! \name Closed-form derivatives of astro_x_position__xo
  //! The functions `astro_x_position__xo_D_i` and `astro_x_position__xo_D_i_j` (`i`, `j` in `1..7`, `i<=j`) are
  //! the first partial derivative with respect to the `i`-th argument and the second partial
  //! derivative with respect to the `i`-th and `j`-th arguments of the position function
  //! `astro_x_position__xo(p,f,g,h,k,L,retrograde)`, i.e. the arguments are numbered in the order `p,f,g,h,k,L,retrograde`.
  //! Same arguments as the function: `real_type`, in the same order.
  //! These closed-form derivatives are generated code, defined in Astro_functions.cc.
  //! @{

  //! First or second partial derivative of astro_x_position__xo with respect to the arguments given by the suffix (`_D_i` or `_D_i_j`), see the group description.
  real_type astro_x_position__xo_D_1   ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__retrograde );
  real_type astro_x_position__xo_D_1_1 ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__retrograde );
  real_type astro_x_position__xo_D_1_2 ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__retrograde );
  real_type astro_x_position__xo_D_1_3 ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__retrograde );
  real_type astro_x_position__xo_D_1_4 ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__retrograde );
  real_type astro_x_position__xo_D_1_5 ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__retrograde );
  real_type astro_x_position__xo_D_1_6 ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__retrograde );
  real_type astro_x_position__xo_D_1_7 ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__retrograde );
  real_type astro_x_position__xo_D_2   ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__retrograde );
  real_type astro_x_position__xo_D_2_2 ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__retrograde );
  real_type astro_x_position__xo_D_2_3 ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__retrograde );
  real_type astro_x_position__xo_D_2_4 ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__retrograde );
  real_type astro_x_position__xo_D_2_5 ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__retrograde );
  real_type astro_x_position__xo_D_2_6 ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__retrograde );
  real_type astro_x_position__xo_D_2_7 ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__retrograde );
  real_type astro_x_position__xo_D_3   ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__retrograde );
  real_type astro_x_position__xo_D_3_3 ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__retrograde );
  real_type astro_x_position__xo_D_3_4 ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__retrograde );
  real_type astro_x_position__xo_D_3_5 ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__retrograde );
  real_type astro_x_position__xo_D_3_6 ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__retrograde );
  real_type astro_x_position__xo_D_3_7 ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__retrograde );
  real_type astro_x_position__xo_D_4   ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__retrograde );
  real_type astro_x_position__xo_D_4_4 ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__retrograde );
  real_type astro_x_position__xo_D_4_5 ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__retrograde );
  real_type astro_x_position__xo_D_4_6 ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__retrograde );
  real_type astro_x_position__xo_D_4_7 ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__retrograde );
  real_type astro_x_position__xo_D_5   ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__retrograde );
  real_type astro_x_position__xo_D_5_5 ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__retrograde );
  real_type astro_x_position__xo_D_5_6 ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__retrograde );
  real_type astro_x_position__xo_D_5_7 ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__retrograde );
  real_type astro_x_position__xo_D_6   ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__retrograde );
  real_type astro_x_position__xo_D_6_6 ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__retrograde );
  real_type astro_x_position__xo_D_6_7 ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__retrograde );
  real_type astro_x_position__xo_D_7   ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__retrograde );
  real_type astro_x_position__xo_D_7_7 ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__retrograde );
  //! @}

  //real_type astro_y_position__xo       ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__retrograde );
  //! \name Closed-form derivatives of astro_y_position__xo
  //! The functions `astro_y_position__xo_D_i` and `astro_y_position__xo_D_i_j` (`i`, `j` in `1..7`, `i<=j`) are
  //! the first partial derivative with respect to the `i`-th argument and the second partial
  //! derivative with respect to the `i`-th and `j`-th arguments of the position function
  //! `astro_y_position__xo(p,f,g,h,k,L,retrograde)`, i.e. the arguments are numbered in the order `p,f,g,h,k,L,retrograde`.
  //! Same arguments as the function: `real_type`, in the same order.
  //! These closed-form derivatives are generated code, defined in Astro_functions.cc.
  //! @{

  //! First or second partial derivative of astro_y_position__xo with respect to the arguments given by the suffix (`_D_i` or `_D_i_j`), see the group description.
  real_type astro_y_position__xo_D_1   ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__retrograde );
  real_type astro_y_position__xo_D_1_1 ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__retrograde );
  real_type astro_y_position__xo_D_1_2 ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__retrograde );
  real_type astro_y_position__xo_D_1_3 ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__retrograde );
  real_type astro_y_position__xo_D_1_4 ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__retrograde );
  real_type astro_y_position__xo_D_1_5 ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__retrograde );
  real_type astro_y_position__xo_D_1_6 ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__retrograde );
  real_type astro_y_position__xo_D_1_7 ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__retrograde );
  real_type astro_y_position__xo_D_2   ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__retrograde );
  real_type astro_y_position__xo_D_2_2 ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__retrograde );
  real_type astro_y_position__xo_D_2_3 ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__retrograde );
  real_type astro_y_position__xo_D_2_4 ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__retrograde );
  real_type astro_y_position__xo_D_2_5 ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__retrograde );
  real_type astro_y_position__xo_D_2_6 ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__retrograde );
  real_type astro_y_position__xo_D_2_7 ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__retrograde );
  real_type astro_y_position__xo_D_3   ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__retrograde );
  real_type astro_y_position__xo_D_3_3 ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__retrograde );
  real_type astro_y_position__xo_D_3_4 ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__retrograde );
  real_type astro_y_position__xo_D_3_5 ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__retrograde );
  real_type astro_y_position__xo_D_3_6 ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__retrograde );
  real_type astro_y_position__xo_D_3_7 ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__retrograde );
  real_type astro_y_position__xo_D_4   ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__retrograde );
  real_type astro_y_position__xo_D_4_4 ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__retrograde );
  real_type astro_y_position__xo_D_4_5 ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__retrograde );
  real_type astro_y_position__xo_D_4_6 ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__retrograde );
  real_type astro_y_position__xo_D_4_7 ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__retrograde );
  real_type astro_y_position__xo_D_5   ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__retrograde );
  real_type astro_y_position__xo_D_5_5 ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__retrograde );
  real_type astro_y_position__xo_D_5_6 ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__retrograde );
  real_type astro_y_position__xo_D_5_7 ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__retrograde );
  real_type astro_y_position__xo_D_6   ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__retrograde );
  real_type astro_y_position__xo_D_6_6 ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__retrograde );
  real_type astro_y_position__xo_D_6_7 ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__retrograde );
  real_type astro_y_position__xo_D_7   ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__retrograde );
  real_type astro_y_position__xo_D_7_7 ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__retrograde );
  //! @}

  //real_type astro_z_position__xo       ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__retrograde );
  //! \name Closed-form derivatives of astro_z_position__xo
  //! The functions `astro_z_position__xo_D_i` and `astro_z_position__xo_D_i_j` (`i`, `j` in `1..7`, `i<=j`) are
  //! the first partial derivative with respect to the `i`-th argument and the second partial
  //! derivative with respect to the `i`-th and `j`-th arguments of the position function
  //! `astro_z_position__xo(p,f,g,h,k,L,retrograde)`, i.e. the arguments are numbered in the order `p,f,g,h,k,L,retrograde`.
  //! Same arguments as the function: `real_type`, in the same order.
  //! These closed-form derivatives are generated code, defined in Astro_functions.cc.
  //! @{

  //! First or second partial derivative of astro_z_position__xo with respect to the arguments given by the suffix (`_D_i` or `_D_i_j`), see the group description.
  real_type astro_z_position__xo_D_1   ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__retrograde );
  real_type astro_z_position__xo_D_1_1 ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__retrograde );
  real_type astro_z_position__xo_D_1_2 ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__retrograde );
  real_type astro_z_position__xo_D_1_3 ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__retrograde );
  real_type astro_z_position__xo_D_1_4 ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__retrograde );
  real_type astro_z_position__xo_D_1_5 ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__retrograde );
  real_type astro_z_position__xo_D_1_6 ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__retrograde );
  real_type astro_z_position__xo_D_1_7 ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__retrograde );
  real_type astro_z_position__xo_D_2   ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__retrograde );
  real_type astro_z_position__xo_D_2_2 ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__retrograde );
  real_type astro_z_position__xo_D_2_3 ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__retrograde );
  real_type astro_z_position__xo_D_2_4 ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__retrograde );
  real_type astro_z_position__xo_D_2_5 ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__retrograde );
  real_type astro_z_position__xo_D_2_6 ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__retrograde );
  real_type astro_z_position__xo_D_2_7 ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__retrograde );
  real_type astro_z_position__xo_D_3   ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__retrograde );
  real_type astro_z_position__xo_D_3_3 ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__retrograde );
  real_type astro_z_position__xo_D_3_4 ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__retrograde );
  real_type astro_z_position__xo_D_3_5 ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__retrograde );
  real_type astro_z_position__xo_D_3_6 ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__retrograde );
  real_type astro_z_position__xo_D_3_7 ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__retrograde );
  real_type astro_z_position__xo_D_4   ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__retrograde );
  real_type astro_z_position__xo_D_4_4 ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__retrograde );
  real_type astro_z_position__xo_D_4_5 ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__retrograde );
  real_type astro_z_position__xo_D_4_6 ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__retrograde );
  real_type astro_z_position__xo_D_4_7 ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__retrograde );
  real_type astro_z_position__xo_D_5   ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__retrograde );
  real_type astro_z_position__xo_D_5_5 ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__retrograde );
  real_type astro_z_position__xo_D_5_6 ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__retrograde );
  real_type astro_z_position__xo_D_5_7 ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__retrograde );
  real_type astro_z_position__xo_D_6   ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__retrograde );
  real_type astro_z_position__xo_D_6_6 ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__retrograde );
  real_type astro_z_position__xo_D_6_7 ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__retrograde );
  real_type astro_z_position__xo_D_7   ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__retrograde );
  real_type astro_z_position__xo_D_7_7 ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__retrograde );
  //! @}

  //real_type astro_x_velocity__xo       ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__muS, real_type xo__retrograde );
  //! \name Closed-form derivatives of astro_x_velocity__xo
  //! The functions `astro_x_velocity__xo_D_i` and `astro_x_velocity__xo_D_i_j` (`i`, `j` in `1..8`, `i<=j`) are
  //! the first partial derivative with respect to the `i`-th argument and the second partial
  //! derivative with respect to the `i`-th and `j`-th arguments of the velocity function
  //! `astro_x_velocity__xo(p,f,g,h,k,L,muS,retrograde)`, i.e. the arguments are numbered in the order `p,f,g,h,k,L,muS,retrograde`.
  //! Same arguments as the function: `real_type`, in the same order.
  //! These closed-form derivatives are generated code, defined in Astro_functions.cc.
  //! @{

  //! First or second partial derivative of astro_x_velocity__xo with respect to the arguments given by the suffix (`_D_i` or `_D_i_j`), see the group description.
  real_type astro_x_velocity__xo_D_1   ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__muS, real_type xo__retrograde );
  real_type astro_x_velocity__xo_D_1_1 ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__muS, real_type xo__retrograde );
  real_type astro_x_velocity__xo_D_1_2 ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__muS, real_type xo__retrograde );
  real_type astro_x_velocity__xo_D_1_3 ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__muS, real_type xo__retrograde );
  real_type astro_x_velocity__xo_D_1_4 ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__muS, real_type xo__retrograde );
  real_type astro_x_velocity__xo_D_1_5 ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__muS, real_type xo__retrograde );
  real_type astro_x_velocity__xo_D_1_6 ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__muS, real_type xo__retrograde );
  real_type astro_x_velocity__xo_D_1_7 ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__muS, real_type xo__retrograde );
  real_type astro_x_velocity__xo_D_1_8 ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__muS, real_type xo__retrograde );
  real_type astro_x_velocity__xo_D_2   ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__muS, real_type xo__retrograde );
  real_type astro_x_velocity__xo_D_2_2 ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__muS, real_type xo__retrograde );
  real_type astro_x_velocity__xo_D_2_3 ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__muS, real_type xo__retrograde );
  real_type astro_x_velocity__xo_D_2_4 ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__muS, real_type xo__retrograde );
  real_type astro_x_velocity__xo_D_2_5 ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__muS, real_type xo__retrograde );
  real_type astro_x_velocity__xo_D_2_6 ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__muS, real_type xo__retrograde );
  real_type astro_x_velocity__xo_D_2_7 ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__muS, real_type xo__retrograde );
  real_type astro_x_velocity__xo_D_2_8 ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__muS, real_type xo__retrograde );
  real_type astro_x_velocity__xo_D_3   ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__muS, real_type xo__retrograde );
  real_type astro_x_velocity__xo_D_3_3 ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__muS, real_type xo__retrograde );
  real_type astro_x_velocity__xo_D_3_4 ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__muS, real_type xo__retrograde );
  real_type astro_x_velocity__xo_D_3_5 ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__muS, real_type xo__retrograde );
  real_type astro_x_velocity__xo_D_3_6 ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__muS, real_type xo__retrograde );
  real_type astro_x_velocity__xo_D_3_7 ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__muS, real_type xo__retrograde );
  real_type astro_x_velocity__xo_D_3_8 ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__muS, real_type xo__retrograde );
  real_type astro_x_velocity__xo_D_4   ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__muS, real_type xo__retrograde );
  real_type astro_x_velocity__xo_D_4_4 ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__muS, real_type xo__retrograde );
  real_type astro_x_velocity__xo_D_4_5 ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__muS, real_type xo__retrograde );
  real_type astro_x_velocity__xo_D_4_6 ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__muS, real_type xo__retrograde );
  real_type astro_x_velocity__xo_D_4_7 ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__muS, real_type xo__retrograde );
  real_type astro_x_velocity__xo_D_4_8 ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__muS, real_type xo__retrograde );
  real_type astro_x_velocity__xo_D_5   ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__muS, real_type xo__retrograde );
  real_type astro_x_velocity__xo_D_5_5 ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__muS, real_type xo__retrograde );
  real_type astro_x_velocity__xo_D_5_6 ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__muS, real_type xo__retrograde );
  real_type astro_x_velocity__xo_D_5_7 ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__muS, real_type xo__retrograde );
  real_type astro_x_velocity__xo_D_5_8 ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__muS, real_type xo__retrograde );
  real_type astro_x_velocity__xo_D_6   ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__muS, real_type xo__retrograde );
  real_type astro_x_velocity__xo_D_6_6 ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__muS, real_type xo__retrograde );
  real_type astro_x_velocity__xo_D_6_7 ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__muS, real_type xo__retrograde );
  real_type astro_x_velocity__xo_D_6_8 ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__muS, real_type xo__retrograde );
  real_type astro_x_velocity__xo_D_7   ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__muS, real_type xo__retrograde );
  real_type astro_x_velocity__xo_D_7_7 ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__muS, real_type xo__retrograde );
  real_type astro_x_velocity__xo_D_7_8 ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__muS, real_type xo__retrograde );
  real_type astro_x_velocity__xo_D_8   ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__muS, real_type xo__retrograde );
  real_type astro_x_velocity__xo_D_8_8 ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__muS, real_type xo__retrograde );
  //! @}

  //real_type astro_y_velocity__xo       ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__muS, real_type xo__retrograde );
  //! \name Closed-form derivatives of astro_y_velocity__xo
  //! The functions `astro_y_velocity__xo_D_i` and `astro_y_velocity__xo_D_i_j` (`i`, `j` in `1..8`, `i<=j`) are
  //! the first partial derivative with respect to the `i`-th argument and the second partial
  //! derivative with respect to the `i`-th and `j`-th arguments of the velocity function
  //! `astro_y_velocity__xo(p,f,g,h,k,L,muS,retrograde)`, i.e. the arguments are numbered in the order `p,f,g,h,k,L,muS,retrograde`.
  //! Same arguments as the function: `real_type`, in the same order.
  //! These closed-form derivatives are generated code, defined in Astro_functions.cc.
  //! @{

  //! First or second partial derivative of astro_y_velocity__xo with respect to the arguments given by the suffix (`_D_i` or `_D_i_j`), see the group description.
  real_type astro_y_velocity__xo_D_1   ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__muS, real_type xo__retrograde );
  real_type astro_y_velocity__xo_D_1_1 ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__muS, real_type xo__retrograde );
  real_type astro_y_velocity__xo_D_1_2 ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__muS, real_type xo__retrograde );
  real_type astro_y_velocity__xo_D_1_3 ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__muS, real_type xo__retrograde );
  real_type astro_y_velocity__xo_D_1_4 ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__muS, real_type xo__retrograde );
  real_type astro_y_velocity__xo_D_1_5 ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__muS, real_type xo__retrograde );
  real_type astro_y_velocity__xo_D_1_6 ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__muS, real_type xo__retrograde );
  real_type astro_y_velocity__xo_D_1_7 ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__muS, real_type xo__retrograde );
  real_type astro_y_velocity__xo_D_1_8 ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__muS, real_type xo__retrograde );
  real_type astro_y_velocity__xo_D_2   ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__muS, real_type xo__retrograde );
  real_type astro_y_velocity__xo_D_2_2 ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__muS, real_type xo__retrograde );
  real_type astro_y_velocity__xo_D_2_3 ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__muS, real_type xo__retrograde );
  real_type astro_y_velocity__xo_D_2_4 ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__muS, real_type xo__retrograde );
  real_type astro_y_velocity__xo_D_2_5 ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__muS, real_type xo__retrograde );
  real_type astro_y_velocity__xo_D_2_6 ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__muS, real_type xo__retrograde );
  real_type astro_y_velocity__xo_D_2_7 ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__muS, real_type xo__retrograde );
  real_type astro_y_velocity__xo_D_2_8 ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__muS, real_type xo__retrograde );
  real_type astro_y_velocity__xo_D_3   ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__muS, real_type xo__retrograde );
  real_type astro_y_velocity__xo_D_3_3 ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__muS, real_type xo__retrograde );
  real_type astro_y_velocity__xo_D_3_4 ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__muS, real_type xo__retrograde );
  real_type astro_y_velocity__xo_D_3_5 ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__muS, real_type xo__retrograde );
  real_type astro_y_velocity__xo_D_3_6 ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__muS, real_type xo__retrograde );
  real_type astro_y_velocity__xo_D_3_7 ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__muS, real_type xo__retrograde );
  real_type astro_y_velocity__xo_D_3_8 ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__muS, real_type xo__retrograde );
  real_type astro_y_velocity__xo_D_4   ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__muS, real_type xo__retrograde );
  real_type astro_y_velocity__xo_D_4_4 ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__muS, real_type xo__retrograde );
  real_type astro_y_velocity__xo_D_4_5 ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__muS, real_type xo__retrograde );
  real_type astro_y_velocity__xo_D_4_6 ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__muS, real_type xo__retrograde );
  real_type astro_y_velocity__xo_D_4_7 ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__muS, real_type xo__retrograde );
  real_type astro_y_velocity__xo_D_4_8 ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__muS, real_type xo__retrograde );
  real_type astro_y_velocity__xo_D_5   ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__muS, real_type xo__retrograde );
  real_type astro_y_velocity__xo_D_5_5 ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__muS, real_type xo__retrograde );
  real_type astro_y_velocity__xo_D_5_6 ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__muS, real_type xo__retrograde );
  real_type astro_y_velocity__xo_D_5_7 ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__muS, real_type xo__retrograde );
  real_type astro_y_velocity__xo_D_5_8 ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__muS, real_type xo__retrograde );
  real_type astro_y_velocity__xo_D_6   ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__muS, real_type xo__retrograde );
  real_type astro_y_velocity__xo_D_6_6 ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__muS, real_type xo__retrograde );
  real_type astro_y_velocity__xo_D_6_7 ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__muS, real_type xo__retrograde );
  real_type astro_y_velocity__xo_D_6_8 ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__muS, real_type xo__retrograde );
  real_type astro_y_velocity__xo_D_7   ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__muS, real_type xo__retrograde );
  real_type astro_y_velocity__xo_D_7_7 ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__muS, real_type xo__retrograde );
  real_type astro_y_velocity__xo_D_7_8 ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__muS, real_type xo__retrograde );
  real_type astro_y_velocity__xo_D_8   ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__muS, real_type xo__retrograde );
  real_type astro_y_velocity__xo_D_8_8 ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__muS, real_type xo__retrograde );
  //! @}

  //real_type astro_z_velocity__xo       ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__muS, real_type xo__retrograde );
  //! \name Closed-form derivatives of astro_z_velocity__xo
  //! The functions `astro_z_velocity__xo_D_i` and `astro_z_velocity__xo_D_i_j` (`i`, `j` in `1..8`, `i<=j`) are
  //! the first partial derivative with respect to the `i`-th argument and the second partial
  //! derivative with respect to the `i`-th and `j`-th arguments of the velocity function
  //! `astro_z_velocity__xo(p,f,g,h,k,L,muS,retrograde)`, i.e. the arguments are numbered in the order `p,f,g,h,k,L,muS,retrograde`.
  //! Same arguments as the function: `real_type`, in the same order.
  //! These closed-form derivatives are generated code, defined in Astro_functions.cc.
  //! @{

  //! First or second partial derivative of astro_z_velocity__xo with respect to the arguments given by the suffix (`_D_i` or `_D_i_j`), see the group description.
  real_type astro_z_velocity__xo_D_1   ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__muS, real_type xo__retrograde );
  real_type astro_z_velocity__xo_D_1_1 ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__muS, real_type xo__retrograde );
  real_type astro_z_velocity__xo_D_1_2 ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__muS, real_type xo__retrograde );
  real_type astro_z_velocity__xo_D_1_3 ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__muS, real_type xo__retrograde );
  real_type astro_z_velocity__xo_D_1_4 ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__muS, real_type xo__retrograde );
  real_type astro_z_velocity__xo_D_1_5 ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__muS, real_type xo__retrograde );
  real_type astro_z_velocity__xo_D_1_6 ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__muS, real_type xo__retrograde );
  real_type astro_z_velocity__xo_D_1_7 ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__muS, real_type xo__retrograde );
  real_type astro_z_velocity__xo_D_1_8 ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__muS, real_type xo__retrograde );
  real_type astro_z_velocity__xo_D_2   ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__muS, real_type xo__retrograde );
  real_type astro_z_velocity__xo_D_2_2 ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__muS, real_type xo__retrograde );
  real_type astro_z_velocity__xo_D_2_3 ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__muS, real_type xo__retrograde );
  real_type astro_z_velocity__xo_D_2_4 ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__muS, real_type xo__retrograde );
  real_type astro_z_velocity__xo_D_2_5 ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__muS, real_type xo__retrograde );
  real_type astro_z_velocity__xo_D_2_6 ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__muS, real_type xo__retrograde );
  real_type astro_z_velocity__xo_D_2_7 ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__muS, real_type xo__retrograde );
  real_type astro_z_velocity__xo_D_2_8 ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__muS, real_type xo__retrograde );
  real_type astro_z_velocity__xo_D_3   ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__muS, real_type xo__retrograde );
  real_type astro_z_velocity__xo_D_3_3 ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__muS, real_type xo__retrograde );
  real_type astro_z_velocity__xo_D_3_4 ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__muS, real_type xo__retrograde );
  real_type astro_z_velocity__xo_D_3_5 ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__muS, real_type xo__retrograde );
  real_type astro_z_velocity__xo_D_3_6 ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__muS, real_type xo__retrograde );
  real_type astro_z_velocity__xo_D_3_7 ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__muS, real_type xo__retrograde );
  real_type astro_z_velocity__xo_D_3_8 ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__muS, real_type xo__retrograde );
  real_type astro_z_velocity__xo_D_4   ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__muS, real_type xo__retrograde );
  real_type astro_z_velocity__xo_D_4_4 ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__muS, real_type xo__retrograde );
  real_type astro_z_velocity__xo_D_4_5 ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__muS, real_type xo__retrograde );
  real_type astro_z_velocity__xo_D_4_6 ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__muS, real_type xo__retrograde );
  real_type astro_z_velocity__xo_D_4_7 ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__muS, real_type xo__retrograde );
  real_type astro_z_velocity__xo_D_4_8 ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__muS, real_type xo__retrograde );
  real_type astro_z_velocity__xo_D_5   ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__muS, real_type xo__retrograde );
  real_type astro_z_velocity__xo_D_5_5 ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__muS, real_type xo__retrograde );
  real_type astro_z_velocity__xo_D_5_6 ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__muS, real_type xo__retrograde );
  real_type astro_z_velocity__xo_D_5_7 ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__muS, real_type xo__retrograde );
  real_type astro_z_velocity__xo_D_5_8 ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__muS, real_type xo__retrograde );
  real_type astro_z_velocity__xo_D_6   ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__muS, real_type xo__retrograde );
  real_type astro_z_velocity__xo_D_6_6 ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__muS, real_type xo__retrograde );
  real_type astro_z_velocity__xo_D_6_7 ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__muS, real_type xo__retrograde );
  real_type astro_z_velocity__xo_D_6_8 ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__muS, real_type xo__retrograde );
  real_type astro_z_velocity__xo_D_7   ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__muS, real_type xo__retrograde );
  real_type astro_z_velocity__xo_D_7_7 ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__muS, real_type xo__retrograde );
  real_type astro_z_velocity__xo_D_7_8 ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__muS, real_type xo__retrograde );
  real_type astro_z_velocity__xo_D_8   ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__muS, real_type xo__retrograde );
  real_type astro_z_velocity__xo_D_8_8 ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__h, real_type xo__k, real_type xo__L, real_type xo__muS, real_type xo__retrograde );
  //! @}

  //real_type astro_ray__xo              ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__L );
  //! \name Closed-form derivatives of astro_ray__xo
  //! The functions `astro_ray__xo_D_i` and `astro_ray__xo_D_i_j` (`i`, `j` in `1..4`, `i<=j`) are
  //! the first partial derivative with respect to the `i`-th argument and the second partial
  //! derivative with respect to the `i`-th and `j`-th arguments of the distance function
  //! `astro_ray__xo(p,f,g,L)`, i.e. the arguments are numbered in the order `p,f,g,L`.
  //! Same arguments as the function: `real_type`, in the same order.
  //! These closed-form derivatives are generated code, defined in Astro_functions.cc.
  //! @{

  //! First or second partial derivative of astro_ray__xo with respect to the arguments given by the suffix (`_D_i` or `_D_i_j`), see the group description.
  real_type astro_ray__xo_D_1   ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__L );
  real_type astro_ray__xo_D_2   ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__L );
  real_type astro_ray__xo_D_3   ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__L );
  real_type astro_ray__xo_D_4   ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__L );
  real_type astro_ray__xo_D_1_1 ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__L );
  real_type astro_ray__xo_D_1_2 ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__L );
  real_type astro_ray__xo_D_1_3 ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__L );
  real_type astro_ray__xo_D_1_4 ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__L );
  real_type astro_ray__xo_D_2_2 ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__L );
  real_type astro_ray__xo_D_2_3 ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__L );
  real_type astro_ray__xo_D_2_4 ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__L );
  real_type astro_ray__xo_D_3_3 ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__L );
  real_type astro_ray__xo_D_3_4 ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__L );
  real_type astro_ray__xo_D_4_4 ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__L );
  //! @}

  //real_type astro_vel__xo              ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__L, real_type xo__muS );
  //! \name Closed-form derivatives of astro_vel__xo
  //! The functions `astro_vel__xo_D_i` and `astro_vel__xo_D_i_j` (`i`, `j` in `1..5`, `i<=j`) are
  //! the first partial derivative with respect to the `i`-th argument and the second partial
  //! derivative with respect to the `i`-th and `j`-th arguments of the speed function
  //! `astro_vel__xo(p,f,g,L,muS)`, i.e. the arguments are numbered in the order `p,f,g,L,muS`.
  //! Same arguments as the function: `real_type`, in the same order.
  //! These closed-form derivatives are generated code, defined in Astro_functions.cc.
  //! @{

  //! First or second partial derivative of astro_vel__xo with respect to the arguments given by the suffix (`_D_i` or `_D_i_j`), see the group description.
  real_type astro_vel__xo_D_1   ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__L, real_type xo__muS );
  real_type astro_vel__xo_D_2   ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__L, real_type xo__muS );
  real_type astro_vel__xo_D_3   ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__L, real_type xo__muS );
  real_type astro_vel__xo_D_4   ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__L, real_type xo__muS );
  real_type astro_vel__xo_D_5   ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__L, real_type xo__muS );
  real_type astro_vel__xo_D_1_1 ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__L, real_type xo__muS );
  real_type astro_vel__xo_D_1_2 ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__L, real_type xo__muS );
  real_type astro_vel__xo_D_1_3 ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__L, real_type xo__muS );
  real_type astro_vel__xo_D_1_4 ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__L, real_type xo__muS );
  real_type astro_vel__xo_D_1_5 ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__L, real_type xo__muS );
  real_type astro_vel__xo_D_2_2 ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__L, real_type xo__muS );
  real_type astro_vel__xo_D_2_3 ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__L, real_type xo__muS );
  real_type astro_vel__xo_D_2_4 ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__L, real_type xo__muS );
  real_type astro_vel__xo_D_2_5 ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__L, real_type xo__muS );
  real_type astro_vel__xo_D_3_3 ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__L, real_type xo__muS );
  real_type astro_vel__xo_D_3_4 ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__L, real_type xo__muS );
  real_type astro_vel__xo_D_3_5 ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__L, real_type xo__muS );
  real_type astro_vel__xo_D_4_4 ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__L, real_type xo__muS );
  real_type astro_vel__xo_D_4_5 ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__L, real_type xo__muS );
  real_type astro_vel__xo_D_5_5 ( real_type xo__p, real_type xo__f, real_type xo__g, real_type xo__L, real_type xo__muS );
  //! @}
}

#endif

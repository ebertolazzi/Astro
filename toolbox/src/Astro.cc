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

#include "Astro.hh"

namespace AstroLib {

  using std::abs;
  using std::sqrt;
  using std::tan;
  using std::sin;
  using std::cos;
  using std::tanh;
  using std::sinh;
  using std::cosh;
  using std::atan;
  using std::atan2;

  bool
  check_EQ_for_consistency(
    real_type p,
    real_type f,
    real_type g,
    real_type h,
    real_type k,
    real_type L0
  ) {
    real_type hk = h*h+k*k;
    real_type e  = hypot(f,g);

    bool ok = p > 0 && hk < 1;
    if ( ok && e > 1 ) {
      real_type theta0  = L0-atan2(g,f);
      angle_in_range_symm(theta0); // L0 may contain extra revolutions
      real_type max_ang = 2*atan( sqrt( (e+1)/(e-1) ) ); // = acos(-1/e)
      ok = abs(theta0) < max_ang;
    }
    return ok;
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  Astro::Astro( string_view __name )
  : m_name(__name)
  {}

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  Astro::Astro()
  : Astro("noname")
  {}

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  bool
  Astro::check_for_consistency() const {
    return check_EQ_for_consistency( m_EQ, m_L0 );
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  real_type
  Astro::latitude_of_periapsis() const {
    real_type angle = m_K.omega+m_K.Omega;
    angle_in_range(angle);
    return angle;
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  real_type
  Astro::latitude_of_apoapsis() const {
    real_type angle = m_K.omega+m_K.Omega+m_pi;
    angle_in_range(angle);
    return angle;
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  //!
  //! Partial derivatives of the mean anomaly \f$ M(\theta,e) \f$ with
  //! respect to the true anomaly and the eccentricity:
  //!
  //!  - elliptic:   \f$ M_\theta = (1-e^2)^{3/2}/(1+e\cos\theta)^2 \f$,
  //!                \f$ M_e = -\sin\theta(2+e\cos\theta)\sqrt{1-e^2}/(1+e\cos\theta)^2 \f$
  //!  - hyperbolic: \f$ M_\theta = (e^2-1)^{3/2}/(1+e\cos\theta)^2 \f$,
  //!                \f$ M_e = \sin\theta(2+e\cos\theta)\sqrt{e^2-1}/(1+e\cos\theta)^2 \f$
  //!
  static
  void
  mean_anomaly_theta_e_derivatives(
    real_type   theta,
    real_type   e,
    real_type & M_theta,
    real_type & M_e
  ) {
    real_type C  = cos(theta);
    real_type S  = sin(theta);
    real_type t1 = e <= 1 ? (1-e)*(1+e) : (e-1)*(e+1);
    real_type t2 = sqrt(t1);
    real_type t3 = C*e;
    real_type t4 = 1/(1+t3); t4 *= t4 * t2;
    M_theta = t1 * t4;
    M_e     = (e <= 1 ? -S : S) * (t3+2) * t4;
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  void
  Astro::M0_Mdot_grad_eval() {
    real_type f    = m_EQ.f;
    real_type g    = m_EQ.g;
    real_type absa = m_K.a > 0 ? m_K.a : -m_K.a;
    real_type e    = m_K.e;

    Utils::Check(
      m_muS > 0 && absa > 0,
      "Astro::M0_Mdot_grad_eval, mu = {} and |a| = {} must be > 0!\n",
      m_muS, absa
    );

    {
      real_type t1 = sqrt(m_muS);
      real_type t2 = pow(absa, -1.5);
      real_type t3 = 1/(1-e*e);

      m_Mdot = t1 * t2;

      // Mdot = sqrt(mu) |a|^(-3/2),  |a| = p/|1-e^2|,  e^2 = f^2+g^2
      //   dMdot/dp = -3/2 Mdot/p
      //   dMdot/df = -3 Mdot f/(1-e^2)   (the same expression for e<1 and
      //                                    e>1, since d log|u| = du/u)
      real_type t5 = -3 * m_Mdot * t3;

      m_Mdot_p = -1.5 * m_Mdot / m_EQ.p;
      m_Mdot_f = t5 * f;
      m_Mdot_g = t5 * g;
    }

    /*
      elliptic:   E(t) - e*sin(E(t))  = M0 + (t-t0)* Mdot
      hyperbolic: e*sinh(H(t)) - H(t) = M0 + (t-t0)* Mdot
      for t = t0 -->  M0 = M0(theta0,e) = M0( L0 - arctan(g,f), sqrt(f^2+g^2) )
    */
    mean_anomaly_theta_e_derivatives( m_theta0, e, m_M0_theta0, m_M0_e );
  }

  /*
  //            _
  //   ___  ___| |_ _   _ _ __
  //  / __|/ _ \ __| | | | '_ \
  //  \__ \  __/ |_| |_| | |_) |
  //  |___/\___|\__|\__,_| .__/
  //                     |_|
  */

  string
  Astro::info() const {
    return fmt::format(
      "Astro Name: {} [mode: {}]\n"
      "-------------------------------------------\n"
      "t0  = {:<12} Mdot   = {:<12}\n"
      "M0  = {:<12} L(t0)  = {:<12}\n"
      "muS = {:<12} period = {:<12}\n"
      "Equinoctial        Keplerian\n"
      "-------------------------------------------\n"
      "p = {:<12}   e     = {}\n"
      "f = {:<12}   a     = {}\n"
      "g = {:<12}   i     = {} [degree]\n"
      "h = {:<12}   Omega = {} [degree]\n"
      "k = {:<12}   omega = {} [degree]\n"
      "-------------------------------------------\n",
      m_name, (m_EQ.retrograde?"RETROGRADE":"NORMAL"),
      fmt::format("{:.6}",m_t0),
      fmt::format("{:.6}",m_Mdot),
      fmt::format("{:.6}",m_M0),
      fmt::format("{:.6}",m_L0),
      fmt::format("{:.6}",m_muS),
      fmt::format("{:.6}",period()),
      fmt::format("{:.6}",m_EQ.p), fmt::format("{:.6}",m_K.e),
      fmt::format("{:.6}",m_EQ.f), fmt::format("{:.6}",m_K.a),
      fmt::format("{:.6}",m_EQ.g), fmt::format("{:.6}",radiants_to_degrees(m_K.i)),
      fmt::format("{:.6}",m_EQ.h), fmt::format("{:.6}",radiants_to_degrees(m_K.Omega)),
      fmt::format("{:.6}",m_EQ.k), fmt::format("{:.6}",radiants_to_degrees(m_K.omega))
    );
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  Astro const &
  Astro::setup_Keplerian(
    string_view n,
    real_type   t0,
    real_type   a,
    real_type   e,
    real_type   Omega, // sempre prima Omega "Grande"!!!
    real_type   omega,
    real_type   i,
    real_type   M0,
    real_type   muS
  ) {
    m_name = n;

    m_K.a     = a;
    m_K.e     = e;
    m_K.i     = i;
    m_K.Omega = Omega;
    m_K.omega = omega;
    m_t0      = t0;
    m_M0      = M0;
    m_muS     = muS;

    from_Keplerian_to_Equinoctial( m_K, m_EQ );

    if ( e <= 1 ) {
      real_type E_values[4];
      mean_anomaly_to_E( M0, E_values, 0 );
      m_theta0 = E_to_true_anomaly( E_values[0], e );
    } else {
      real_type H_values[4];
      mean_anomaly_to_H( M0, H_values, 0 );
      m_theta0 = H_to_true_anomaly( H_values[0], e );
    }
    m_L0 = m_theta0 + atan2(m_EQ.g,m_EQ.f);

    M0_Mdot_grad_eval();

    return *this;
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  Astro const &
  Astro::setup_Equinoctial(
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
  ) {

    Utils::Check( p > 0, "Astro::setup_Equinoctial, agument p = {} must be positive!\n", p );

    m_EQ.p = p;
    m_EQ.f = f;
    m_EQ.g = g;
    m_EQ.h = h;
    m_EQ.k = k;

    UTILS_WARNING(
      h*h+k*k <= 1,
      "Astro::setup_Equinoctial, agument h = {} k = {} should be h^2+k^2 < 1\n",
      h, k
    );

    m_EQ.retrograde = retrograde;

    from_equinoctial_to_Keplerian( m_EQ, m_K );

    m_name = n;
    m_t0   = t0;
    m_muS  = muS;
    // Angle corresponding to time t0
    m_L0     = L0;
    m_theta0 = L0-atan2(g,f);
    m_M0     = true_anomaly_to_mean_anomaly( m_theta0, m_K.e );

    M0_Mdot_grad_eval();

    return *this;
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  Astro const &
  Astro::setup_Keplerian( string_view n, GenericContainer const & vars ) {
    return setup_Keplerian(
      n,
      vars("t0")    . get_number(),
      vars("a")     . get_number(),
      vars("e")     . get_number(),
      vars("Omega") . get_number(),
      vars("omega") . get_number(),
      vars("i")     . get_number(),
      vars("M0")    . get_number(),
      vars("muS")   . get_number()
    );
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  Astro const &
  Astro::setup_Equinoctial( string_view n, GenericContainer const & vars ) {
    GenericContainer const & R = vars("retrograde");
    bool retrograde = false;
    if ( R.get_type() == GC_namespace::GC_type::BOOL ) {
      retrograde = R.get_bool();
    } else {
      retrograde = R.get_as_int() != 0;
    }

    return setup_Equinoctial(
      n,
      vars("t0").get_number(),
      vars("p").get_number(),
      vars("f").get_number(),
      vars("g").get_number(),
      vars("h").get_number(),
      vars("k").get_number(),
      retrograde,
      vars("L").get_number(),
      vars("muS").get_number()
    );
  }

  bool
  Astro::setup_using_point_and_velocity(
    dvec3_t const & P,
    dvec3_t const & V,
    real_type       muS,
    real_type       t0
  ) {
    m_t0  = t0;
    m_muS = muS;
    point_and_velocity_to_Equinoctial_and_Keplerian(
      P, V, m_muS, m_EQ, m_L0, m_K, m_theta0, m_M0
    );
    M0_Mdot_grad_eval();
    return true;
  }

  /*
  //   _                      _             _
  //  (_)_ ____   ____ _ _ __(_) __ _ _ __ | |_ ___
  //  | | '_ \ \ / / _` | '__| |/ _` | '_ \| __/ __|
  //  | | | | \ V / (_| | |  | | (_| | | | | |_\__ \
  //  |_|_| |_|\_/ \__,_|_|  |_|\__,_|_| |_|\__|___/
  */
  real_type
  Astro::orbit_energy() const { return -m_muS/(2*m_K.a); }

  /*
  // Elliptic
  // solve E-e*sin(E)=M
  // solve E'-e*cos(E)E'=Mdot
  // solve E''-e*cos(E)E''=-e*sin(E)(E')^2
  //
  // Hyperbolic
  // solve e*sinh(H)-H=M
  // solve e*cosh(H)H'-H'=Mdot
  // solve e*cosh(H)H''-H''=-e*sinh(H)(H')^2
  */
  void
  Astro::eval_E(
    real_type t,
    real_type E_values[],
    integer   nderiv
  ) const {
    real_type M = m_M0 + (t-m_t0) * m_Mdot;
    if ( m_K.e <= 1 ) {
      mean_anomaly_to_E( M, E_values, nderiv );
    } else {
      mean_anomaly_to_H( M, E_values, nderiv );
    }
  }

  //
  // solve E-e*sin(E)=M
  // solve E'-e*cos(E)E'=Mdot
  // solve E''-e*cos(E)E''=-e*sin(E)(E')^2
  //
  //
  // L(t) = theta(t) + omega +/- Omega, theta = true anomaly
  //
  // elliptic   (s = sqrt(1-e^2), D = 1-e*cos(E)):
  //   d theta/dE     =  s/D
  //   d^2 theta/dE^2 = -s*e*sin(E)/D^2
  //   d^3 theta/dE^3 = -s*e*(cos(E)*(1+e*cos(E))-2*e)/D^3
  //
  // hyperbolic (s = sqrt(e^2-1), D = e*cosh(H)-1):
  //   d theta/dH     =  s/D
  //   d^2 theta/dH^2 = -s*e*sinh(H)/D^2
  //   d^3 theta/dH^3 =  s*e*(cosh(H)*(1+e*cosh(H))-2*e)/D^3
  //
  // chain rule (Faa di Bruno), th_k = d^k theta/dE^k, E_k = d^k E/dt^k:
  //   L_1 = th_1 E_1
  //   L_2 = th_1 E_2 + th_2 E_1^2
  //   L_3 = th_1 E_3 + 3 th_2 E_1 E_2 + th_3 E_1^3
  //
  void
  Astro::eval_L(
    real_type t,
    real_type Lvalues[],
    integer   nderiv
  ) const {
    real_type e = m_K.e;
    real_type M = m_M0 + (t-m_t0) * m_Mdot;
    real_type X[4]{0,0,0,0}; // eccentric (or hyperbolic) anomaly and derivatives
    real_type theta, th1{0}, th2{0}, th3{0};
    if ( e <= 1 ) { // caso ellittico
      mean_anomaly_to_E( M, X, nderiv );
      theta = E_to_true_anomaly( X[0], e );
      if ( nderiv >= 1 ) {
        real_type s  = sqrt((1-e)*(1+e));
        real_type cE = cos(X[0]);
        real_type sE = sin(X[0]);
        real_type D  = 1-e*cE;
        th1 = s/D;
        th2 = -s*e*sE/power2(D);
        th3 = -s*e*(cE*(1+e*cE)-2*e)/power3(D);
      }
    } else {
      mean_anomaly_to_H( M, X, nderiv );
      theta = H_to_true_anomaly( X[0], e );
      if ( nderiv >= 1 ) {
        real_type s  = sqrt((e-1)*(e+1));
        real_type cH = cosh(X[0]);
        real_type sH = sinh(X[0]);
        real_type D  = e*cH-1;
        th1 = s/D;
        th2 = -s*e*sH/power2(D);
        th3 = s*e*(cH*(1+e*cH)-2*e)/power3(D);
      }
    }

    Lvalues[0] = theta + m_K.omega; // L = theta + omega + Omega
    if ( m_EQ.retrograde ) Lvalues[0] -= m_K.Omega; // L = theta + omega - Omega
    else                   Lvalues[0] += m_K.Omega; // L = theta + omega + Omega

    if ( nderiv < 1 ) return;
    Lvalues[1] = th1*X[1];
    if ( nderiv < 2 ) return;
    Lvalues[2] = th1*X[2] + th2*power2(X[1]);
    if ( nderiv < 3 ) return;
    Lvalues[3] = th1*X[3] + 3*th2*X[1]*X[2] + th3*power3(X[1]);
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  // E = Eccentric Anomaly
  // M = Mean Anomaly
  //
  // solve E-e*sin(E)=M
  // solve E'-e*cos(E)E'=Mdot
  // solve E''-e*cos(E)E''=-e*sin(E)(E')^2
  //
  // http://en.wikipedia.org/wiki/Eccentric_anomaly
  //

  void
  Astro::mean_anomaly_to_E(
    real_type M,
    real_type Evalues[],
    integer   nderiv
  ) const {

    real_type e = m_K.e;
    // robust safeguarded Newton (E in [0,2pi])
    real_type & E = Evalues[0];
    E = AstroLib::mean_anomaly_to_E( M, e );

    if ( nderiv < 1 ) return;

    // (1-e*cos(E)) E' = Mdot  and its derivatives
    real_type & E_D = Evalues[1];
    real_type cos_E = cos(E);
    real_type bf    = 1 - e*cos_E;
    E_D = m_Mdot/bf;
    if ( nderiv < 2 ) return;

    real_type & E_DD = Evalues[2];
    real_type sin_E  = sin(E);
    E_DD = -e*sin_E*power2(E_D)/bf;
    if ( nderiv < 3 ) return;

    // e*cos(E) E'^3 + 3*e*sin(E) E' E'' + (1-e*cos(E)) E''' = 0
    Evalues[3] = -e*E_D*(cos_E*power2(E_D)+3*sin_E*E_DD)/bf;
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  // H = Hyperbolic Eccentric Anomaly
  // M = Mean Anomaly
  //
  // solve e*sinh(H)-H=M
  // solve e*cosh(H)H'-H'=Mdot
  // solve e*cosh(H)H''-H''=-e*sinh(H)(H')^2
  // solve e*cosh(H)H'''-H'''=-3*e*sinh(H) H' H'' -e*cosh(H)(H')^3
  //

  void
  Astro::mean_anomaly_to_H(
    real_type M,
    real_type Hvalues[],
    integer   nderiv
  ) const {

    real_type e = m_K.e;
    real_type & H = Hvalues[0];
    H = AstroLib::mean_anomaly_to_H( M, e ); // M non va messo "in range"!!!

    if ( nderiv < 1 ) return;

    real_type & H_D  = Hvalues[1];
    real_type cosh_H = cosh(H);
    real_type bf     = e*cosh_H-1;
    H_D = m_Mdot/bf;
    if ( nderiv < 2 ) return;

    real_type & H_DD = Hvalues[2];
    real_type sinh_H = sinh(H);
    H_DD = -e*sinh_H*power2(H_D)/bf;
    if ( nderiv < 3 ) return;

    Hvalues[3] = -e*H_D*(cosh_H*power2(H_D)+3*sinh_H*H_DD)/bf;
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  real_type
  Astro::L_orbital( real_type t ) const {
    real_type L[4];
    eval_L( t, L, 0 );
    return L[0];
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  real_type
  Astro::L_orbital_D( real_type t ) const {
    real_type L[4];
    eval_L( t, L, 1 );
    return L[1];
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  real_type
  Astro::L_orbital_DD( real_type t ) const {
    real_type L[4];
    eval_L( t, L, 2 );
    return L[2];
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  //
  // L(t0+dt) with the revolutions counted from L(t0):
  // the true anomaly is a continuous function of the (unreduced) mean anomaly.
  //
  real_type
  Astro::L_orbital( real_type _t0, real_type dt ) const {
    if ( m_K.e < 1 ) {
      real_type M0 = m_M0 + (_t0-m_t0) * m_Mdot;
      real_type M1 = M0 + dt * m_Mdot;
      real_type dL = mean_anomaly_to_true_anomaly( M1, m_K.e ) -
                     mean_anomaly_to_true_anomaly( M0, m_K.e );
      return L_orbital( _t0 ) + dL;
    } else {
      return L_orbital( _t0 + dt );
    }
  }

  //
  // calcolo tempo t rispetto all'angolo, tbase <= t < tbase + period
  //
  real_type
  Astro::time_from_L_angle( real_type tbase, real_type L ) const {
    Utils::Check(
      m_K.e < 1,
      "Astro::time_from_L_angle(tbase,L), can be used only for elliptic orbits\n"
    );
    real_type theta = L - m_K.omega;
    if ( m_EQ.retrograde ) theta += m_K.Omega;
    else                   theta -= m_K.Omega;

    angle_in_range(theta);
    //real_type E     = 2*atan(sqrt((1-e)/(1+e))*tan(theta/2));
    //real_type E     = 2*atan2(sqrt(1-e)*sin(theta/2),sqrt(1+e)*cos(theta/2));
    //real_type M     = E-e*sin(E);

    //real_type sinE  = sqrt(1-e*e)*(sin(theta)/(1+e*cos(theta)));
    //if ( sinE > 1 ) sinE = 1; else if ( sinE < -1 ) sinE = -1;
    //real_type M     = asin(sinE)-e*sinE;
    real_type E    = 2*atan2(sqrt(1-m_K.e)*sin(theta/2),sqrt(1+m_K.e)*cos(theta/2));
    real_type M    = E-m_K.e*sin(E);
    real_type tres = m_t0 + (M-m_M0)/m_Mdot;
    real_type per  = this->period(); // m_2pi/Mdot
    Utils::Check( per > 0, "Bad period = {}\n", per );
    if ( tres > tbase ) {
      integer numPeriod = integer( (tres-tbase)/per ); // conta i periodi da tbase a tres
      tres -= numPeriod * per;
    } else {
      integer numPeriod = integer( (tbase-tres)/per ); // conta i periodi da tbase a tres
      tres += (1+numPeriod) * per;
    }
    return tres;
  }

  //
  //  solve E-e*sin(E)=M
  //  theta = 2*atan( sqrt( (1+e)/(1-e) ) * tan(E/2) )
  //
  real_type
  Astro::true_anomaly( real_type t ) const {
    real_type E;
    eval_E( t, &E, 0 );
    return eccentric_anomaly_to_true_anomaly(E,m_K.e);
  }

  /*
  //                   _ _   _
  //   _ __   ___  ___(_) |_(_) ___  _ __
  //  | '_ \ / _ \/ __| | __| |/ _ \| '_ \
  //  | |_) | (_) \__ \ | |_| | (_) | | | |
  //  | .__/ \___/|___/_|\__|_|\___/|_| |_|
  //  |_|
  */

  void
  Astro::position_by_L(
    real_type   L,
    real_type & x,
    real_type & y,
    real_type & z
  ) const {
    real_type p    = m_EQ.p;
    real_type f    = m_EQ.f;
    real_type g    = m_EQ.g;
    real_type h    = m_EQ.h;
    real_type k    = m_EQ.k;
    real_type cosL = cos(L);
    real_type sinL = sin(L);
    real_type h2   = h*h;
    real_type k2   = k*k;
    real_type hk   = h*k;
    real_type bf   = p/((1+f*cosL+g*sinL)*(1+h2+k2));
    real_type X    = bf*cosL;
    real_type Y    = bf*sinL;

    real_type I = m_EQ.retrograde ? -1 : 1;

    x = (1+h2-k2)*X+2*I*hk*Y;
    y = I*(1-h2+k2)*Y+2*hk*X;
    z = 2*(h*Y-I*k*X);
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  void
  Astro::position(
    real_type   t,
    real_type & x,
    real_type & y,
    real_type & z
  ) const {
    real_type L[4];
    eval_L( t, L, 0 );
    position_by_L( L[0], x, y, z );
  }

  void
  Astro::position_and_velocity( real_type t, dvec3_t & P, dvec3_t & V ) const {
    real_type L[4];
    eval_L( t, L, 0 );
    equinoctial_to_point_and_velocity( m_EQ, L[0], m_muS, P.data(), V.data() );
  }

  /*
  //             _            _ _
  //  __   _____| | ___   ___(_) |_ _   _
  //  \ \ / / _ \ |/ _ \ / __| | __| | | |
  //   \ V /  __/ | (_) | (__| | |_| |_| |
  //    \_/ \___|_|\___/ \___|_|\__|\__, |
  //                                |___/
  */

  void
  Astro::velocity_by_L(
    real_type   L,
    real_type & vx,
    real_type & vy,
    real_type & vz
  ) const {
    real_type p     = m_EQ.p;
    real_type f     = m_EQ.f;
    real_type g     = m_EQ.g;
    real_type h     = m_EQ.h;
    real_type k     = m_EQ.k;
    real_type h2    = h*h;
    real_type k2    = k*k;
    real_type hk    = h*k;
    real_type bf    = sqrt(m_muS/p)/(1+h2+k2);
    real_type cosLf = bf * (cos(L)+f);
    real_type sinLg = bf * (sin(L)+g);

    real_type I = m_EQ.retrograde ? -1 : 1;

    vx = I*2*hk*cosLf - (1+h2-k2)*sinLg;
    vy = I*(1-h2+k2)*cosLf - 2*hk*sinLg;
    vz = 2 * ( h*cosLf + I*k*sinLg );
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  void
  Astro::velocity(
    real_type   t,
    real_type & vx,
    real_type & vy,
    real_type & vz
  ) const {
    real_type L[4];
    eval_L( t, L, 0 );
    velocity_by_L( L[0], vx, vy, vz );
  }

  /*
  //                      _                _   _
  //    __ _  ___ ___ ___| | ___ _ __ __ _| |_(_) ___  _ __
  //   / _` |/ __/ __/ _ \ |/ _ \ '__/ _` | __| |/ _ \| '_ \
  //  | (_| | (_| (_|  __/ |  __/ | | (_| | |_| | (_) | | | |
  //   \__,_|\___\___\___|_|\___|_|  \__,_|\__|_|\___/|_| |_|
  */

  void
  Astro::acceleration(
    real_type   t,
    real_type & ax,
    real_type & ay,
    real_type & az
  ) const {
    real_type L[4];
    eval_L( t, L, 1 );
    real_type p      = m_EQ.p;
    real_type h      = m_EQ.h;
    real_type k      = m_EQ.k;
    real_type h2     = h*h;
    real_type k2     = k*k;
    real_type hk     = h*k;
    real_type bf     = sqrt(m_muS/p)/(1+h2+k2);
    real_type cosL_D = -bf*sin(L[0])*L[1];
    real_type sinL_D =  bf*cos(L[0])*L[1];

    real_type I = m_EQ.retrograde ? -1 : 1;

    ax = I*2*hk*cosL_D - (1+h2-k2)*sinL_D;
    ay = I*(1-h2+k2)*cosL_D - 2*hk*sinL_D;
    az = 2 * ( h*cosL_D + I*k*sinL_D );
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  void
  Astro::jerk(
    real_type   t,
    real_type & jx,
    real_type & jy,
    real_type & jz
  ) const {
    real_type L[4];
    eval_L( t, L, 2 );
    real_type p      = m_EQ.p;
    real_type h      = m_EQ.h;
    real_type k      = m_EQ.k;
    real_type h2     = h*h;
    real_type k2     = k*k;
    real_type hk     = h*k;
    real_type bf     = sqrt(m_muS/p)/(1+h2+k2);
    real_type cosL_2 = bf * ( -sin(L[0])*L[2] - cos(L[0]) * power2(L[1]) );
    real_type sinL_2 = bf * (  cos(L[0])*L[2] - sin(L[0]) * power2(L[1]) );

    real_type I = m_EQ.retrograde ? -1 : 1;

    jx = I*2*hk*cosL_2 - (1+h2-k2)*sinL_2;
    jy = I*(1-h2+k2)*cosL_2 - 2*hk*sinL_2;
    jz = 2 * ( h*cosL_2 + I*k*sinL_2 );

  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  #if 0

  real_type
  Astro::x_position( real_type t ) const {
    real_type L[4];
    eval_L( t, L, 0 );
    real_type p    = m_EQ.p;
    real_type f    = m_EQ.f;
    real_type g    = m_EQ.g;
    real_type h    = m_EQ.h;
    real_type k    = m_EQ.k;
    real_type cosL = cos(L[0]);
    real_type sinL = sin(L[0]);
    real_type h2   = h*h;
    real_type k2   = k*k;
    real_type hk   = h*k;
    real_type bf   = p/((1+f*cosL+g*sinL)*(1+h2+k2));
    real_type X    = bf*cosL;
    real_type Y    = bf*sinL;

    real_type I = m_EQ.retrograde ? -1 : 1;

    return (1+h2-k2)*X+2*I*hk*Y;
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  real_type
  Astro::y_position( real_type t ) const {
    real_type L[4];
    eval_L( t, L, 0 );
    real_type cosL = cos(L[0]);
    real_type sinL = sin(L[0]);
    real_type p    = m_EQ.p;
    real_type f    = m_EQ.f;
    real_type g    = m_EQ.g;
    real_type h    = m_EQ.h;
    real_type k    = m_EQ.k;
    real_type h2   = h*h;
    real_type k2   = k*k;
    real_type hk   = h*k;
    real_type bf   = p/((1+f*cosL+g*sinL)*(1+h2+k2));
    real_type X    = bf*cosL;
    real_type Y    = bf*sinL;

    real_type I = m_EQ.retrograde ? -1 : 1;

    return I*(1-h2+k2)*Y+2*hk*X;
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  real_type
  Astro::z_position( real_type t ) const {
    real_type L[4];
    eval_L( t, L, 0 );
    real_type cosL = cos(L[0]);
    real_type sinL = sin(L[0]);
    real_type p    = m_EQ.p;
    real_type f    = m_EQ.f;
    real_type g    = m_EQ.g;
    real_type h    = m_EQ.h;
    real_type k    = m_EQ.k;
    real_type h2   = h*h;
    real_type k2   = k*k;
    real_type bf   = p/((1+f*cosL+g*sinL)*(1+h2+k2));
    real_type X    = bf*cosL;
    real_type Y    = bf*sinL;

    real_type I = m_EQ.retrograde ? -1 : 1;

    return 2*(h*Y-I*k*X);
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  real_type
  Astro::x_velocity( real_type t ) const {
    real_type L[4];
    eval_L( t, L, 0 );
    real_type p     = m_EQ.p;
    real_type f     = m_EQ.f;
    real_type g     = m_EQ.g;
    real_type h     = m_EQ.h;
    real_type k     = m_EQ.k;
    real_type h2    = h*h;
    real_type k2    = k*k;
    real_type hk    = h*k;
    real_type bf    = sqrt(m_muS/p)/(1+h2+k2);
    real_type cosLf = bf * (cos(L[0])+f);
    real_type sinLg = bf * (sin(L[0])+g);

    real_type I = m_EQ.retrograde ? -1 : 1;

    return I*2*hk*cosLf - (1+h2-k2)*sinLg;
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  real_type
  Astro::y_velocity( real_type t ) const {
    real_type L[4];
    eval_L( t, L, 0 );
    real_type p     = m_EQ.p;
    real_type f     = m_EQ.f;
    real_type g     = m_EQ.g;
    real_type h     = m_EQ.h;
    real_type k     = m_EQ.k;
    real_type h2    = h*h;
    real_type k2    = k*k;
    real_type hk    = h*k;
    real_type bf    = sqrt(m_muS/p)/(1+h2+k2);
    real_type cosLf = bf * (cos(L[0])+f);
    real_type sinLg = bf * (sin(L[0])+g);

    real_type I = m_EQ.retrograde ? -1 : 1;

    return I*(1-h2+k2)*cosLf - 2*hk*sinLg;
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  real_type
  Astro::z_velocity( real_type t ) const {
    real_type L[4];
    eval_L( t, L, 0 );
    real_type p     = m_EQ.p;
    real_type f     = m_EQ.f;
    real_type g     = m_EQ.g;
    real_type h     = m_EQ.h;
    real_type k     = m_EQ.k;
    real_type h2    = h*h;
    real_type k2    = k*k;
    real_type bf    = sqrt(m_muS/p)/(1+h2+k2);
    real_type cosLf = bf * (cos(L[0])+f);
    real_type sinLg = bf * (sin(L[0])+g);

    real_type I = m_EQ.retrograde ? -1 : 1;

    return 2 * ( h*cosLf + I*k*sinLg );
  }

  #endif

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  real_type
  Astro::x_acceleration( real_type t ) const {
    real_type L[4];
    eval_L( t, L, 1 );
    real_type p      = m_EQ.p;
    real_type h      = m_EQ.h;
    real_type k      = m_EQ.k;
    real_type h2     = h*h;
    real_type k2     = k*k;
    real_type hk     = h*k;
    real_type bf     = sqrt(m_muS/p)/(1+h2+k2);
    real_type cosL_D = -bf*sin(L[0])*L[1];
    real_type sinL_D =  bf*cos(L[0])*L[1];

    real_type I = m_EQ.retrograde ? -1 : 1;

    return I*2*hk*cosL_D - (1+h2-k2)*sinL_D;
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  real_type
  Astro::y_acceleration( real_type t ) const {
    real_type L[4];
    eval_L( t, L, 1 );
    real_type p      = m_EQ.p;
    real_type h      = m_EQ.h;
    real_type k      = m_EQ.k;
    real_type h2     = h*h;
    real_type k2     = k*k;
    real_type hk     = h*k;
    real_type bf     = sqrt(m_muS/p)/(1+h2+k2);
    real_type cosL_D = -bf*sin(L[0])*L[1];
    real_type sinL_D =  bf*cos(L[0])*L[1];

    real_type I = m_EQ.retrograde ? -1 : 1;

    return I*(1-h2+k2)*cosL_D - 2*hk*sinL_D;
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  real_type
  Astro::z_acceleration( real_type t ) const {
    real_type L[4];
    eval_L( t, L, 1 );
    real_type p      = m_EQ.p;
    real_type h      = m_EQ.h;
    real_type k      = m_EQ.k;
    real_type h2     = h*h;
    real_type k2     = k*k;
    real_type bf     = sqrt(m_muS/p)/(1+h2+k2);
    real_type cosL_D = -bf*sin(L[0])*L[1];
    real_type sinL_D =  bf*cos(L[0])*L[1];

    real_type I = m_EQ.retrograde ? -1 : 1;

    return 2 * ( h*cosL_D + I*k*sinL_D );
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  real_type
  Astro::x_jerk( real_type t ) const {
    real_type L[4];
    eval_L( t, L, 2 );
    real_type p      = m_EQ.p;
    real_type h      = m_EQ.h;
    real_type k      = m_EQ.k;
    real_type h2     = h*h;
    real_type k2     = k*k;
    real_type hk     = h*k;
    real_type bf     = sqrt(m_muS/p)/(1+h2+k2);
    real_type cosL   = cos(L[0]);
    real_type sinL   = sin(L[0]);
    real_type cosL_2 = bf * ( -sinL*L[2] - cosL * power2(L[1]) );
    real_type sinL_2 = bf * (  cosL*L[2] - sinL * power2(L[1]) );

    real_type I = m_EQ.retrograde ? -1 : 1;

    return I*2*hk*cosL_2 - (1+h2-k2)*sinL_2;
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  real_type
  Astro::y_jerk( real_type t ) const {
    real_type L[4];
    eval_L( t, L, 2 );
    real_type p      = m_EQ.p;
    real_type h      = m_EQ.h;
    real_type k      = m_EQ.k;
    real_type h2     = h*h;
    real_type k2     = k*k;
    real_type hk     = h*k;
    real_type bf     = sqrt(m_muS/p)/(1+h2+k2);
    real_type cosL   = cos(L[0]);
    real_type sinL   = sin(L[0]);
    real_type cosL_2 = bf * ( -sinL*L[2] - cosL * power2(L[1]) );
    real_type sinL_2 = bf * (  cosL*L[2] - sinL * power2(L[1]) );

    real_type I = m_EQ.retrograde ? -1 : 1;

    return I*(1-h2+k2)*cosL_2 - 2*hk*sinL_2;
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  real_type
  Astro::z_jerk( real_type t ) const {
    real_type L[4];
    eval_L( t, L, 2 );
    real_type p      = m_EQ.p;
    real_type h      = m_EQ.h;
    real_type k      = m_EQ.k;
    real_type h2     = h*h;
    real_type k2     = k*k;
    real_type bf     = sqrt(m_muS/p)/(1+h2+k2);
    real_type cosL   = cos(L[0]);
    real_type sinL   = sin(L[0]);
    real_type cosL_2 = bf * ( -sinL*L[2] - cosL * power2(L[1]) );
    real_type sinL_2 = bf * (  cosL*L[2] - sinL * power2(L[1]) );

    real_type I = m_EQ.retrograde ? -1 : 1;

    return 2 * ( h*cosL_2 + I*k*sinL_2 );
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  real_type
  Astro::radius_by_L( real_type L ) const {
    real_type p = m_EQ.p;
    real_type f = m_EQ.f;
    real_type g = m_EQ.g;
    return p/(1+f*cos(L)+g*sin(L));
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  real_type
  Astro::radius_by_L_D( real_type L ) const {
    real_type p    = m_EQ.p;
    real_type f    = m_EQ.f;
    real_type g    = m_EQ.g;
    real_type sinL = sin(L);
    real_type cosL = cos(L);
    return p*(f*sinL-g*cosL)/power2(1+f*cosL+g*sinL);
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  real_type
  Astro::radius_by_L_DD( real_type L ) const {
    real_type p     = m_EQ.p;
    real_type f     = m_EQ.f;
    real_type g     = m_EQ.g;
    real_type cosL  = cos(L);
    real_type sinL  = sin(L);
    real_type fcosL = f*cosL;
    real_type gsinL = g*sinL;
    real_type tmp   = 1.0+fcosL+gsinL;
    return p*(2*power2(g*cosL-f*sinL)/tmp+(fcosL+gsinL) )/power2(tmp);
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  // normale al piano dell'ellisse
  void
  Astro::normal( real_type N[3] ) const {
    real_type h  = m_EQ.h;
    real_type k  = m_EQ.k;
    real_type k2 = k*k;
    real_type h2 = h*h;
    real_type tmp = 1/(k2+h2+1);
    N[0] =  2*tmp*k;
    N[1] = -2*tmp*h;
    N[2] =  tmp*(1-k2-h2);
    if ( m_EQ.retrograde ) N[2] = -N[2];
  }

  /*
  // terna solidare al satellite
  // colonna 0 = vettore dal satellite verso il centro (fuoco ellisse)
  // colonna 1 = vettore normale a n0 e n2 in derezione opposta alla velocità
  // colonna 2 = normale al piano
  // NB: la matrice inversa è la trasposta
  */
  void
  Astro::local_frame_by_L( real_type L, real_type M[3][3] ) const {
    real_type p    = m_EQ.p;
    real_type f    = m_EQ.f;
    real_type g    = m_EQ.g;
    real_type h    = m_EQ.h;
    real_type k    = m_EQ.k;
    real_type cosL = cos(L);
    real_type sinL = sin(L);
    real_type h2   = h*h;
    real_type k2   = k*k;
    real_type hk   = h*k;
    real_type bf   = p/((1+f*cosL+g*sinL)*(1+h2+k2));
    real_type X    = bf*cosL;
    real_type Y    = bf*sinL;

    real_type I = m_EQ.retrograde ? -1 : 1;

    real_type x = (1+h2-k2)*X+2*I*hk*Y;
    real_type y = I*(1-h2+k2)*Y+2*hk*X;
    real_type z = 2*(h*Y-I*k*X);

    real_type bf1   = sqrt(m_muS/p)/(1+h2+k2);
    real_type cosLf = bf1 * (cos(L)+f);
    real_type sinLg = bf1 * (sin(L)+g);

    real_type vx = I*2*hk*cosLf - (1+h2-k2)*sinLg;
    real_type vy = I*(1-h2+k2)*cosLf - 2*hk*sinLg;
    real_type vz = 2 * ( h*cosLf + I*k*sinLg );

    real_type r = sqrt(x*x+y*y+z*z);
    x /= r;
    y /= r;
    z /= r;

    real_type r_cross_v_x = y*vz-z*vy;
    real_type r_cross_v_y = z*vx-x*vz;
    real_type r_cross_v_z = x*vy-y*vx;
    real_type r_cross_v_z_2 = sqrt( r_cross_v_x*r_cross_v_x +
                                    r_cross_v_y*r_cross_v_y +
                                    r_cross_v_z*r_cross_v_z );

    r_cross_v_x /= r_cross_v_z_2;
    r_cross_v_y /= r_cross_v_z_2;
    r_cross_v_z /= r_cross_v_z_2;

    real_type nx = r_cross_v_y*z-r_cross_v_z*y;
    real_type ny = r_cross_v_z*x-r_cross_v_x*z;
    real_type nz = r_cross_v_x*y-r_cross_v_y*x;
    real_type n  = sqrt(nx*nx+ny*ny+nz*nz);

    M[0][0] = x;
    M[0][1] = y;
    M[0][2] = z;

    M[1][0] = nx/n;
    M[1][1] = ny/n;
    M[1][2] = nz/n;

    M[2][0] = r_cross_v_x;
    M[2][1] = r_cross_v_y;
    M[2][2] = r_cross_v_z;
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  void
  Astro::local_frame( real_type t, real_type M[3][3] ) const {
    real_type L = L_orbital(t);
    local_frame_by_L( L, M );
  }

  /*
  // terna del piano dell'ellisse
  // colonna 0 = asse principale ellisse (x)
  // colonna 1 = asse normale all'asse principale (y)
  // colonna 2 = normale al piano ellisse
  */
  void
  Astro::ellipse_frame( real_type M[3][3] ) const {
    real_type h = m_EQ.h;
    real_type k = m_EQ.k;

    real_type h2 = h*h;
    real_type k2 = k*k;
    real_type hk = h*k;
    real_type bf = 1+h2+k2;

    real_type I = m_EQ.retrograde ? -1 : 1;

    M[0][0] = ( 1-k2+h2 ) / bf;
    M[0][1] = ( 2*hk ) / bf;
    M[0][2] = ( -2*I*k ) / bf;

    M[1][0] = ( 2*I*hk ) / bf;
    M[1][1] = ( (1+k2-h2)*I ) / bf;
    M[1][2] = ( 2*h ) / bf;

    M[2][0] = ( 2*k ) / bf;
    M[2][1] = ( -2*h ) / bf;
    M[2][2] = ( I*(1-h2-k2) ) / bf;
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  void
  Astro::make_retrograde() {
    if ( m_EQ.retrograde ) return;
    real_type dO = m_K.omega-m_K.Omega;
    m_EQ.f = m_K.e*cos(dO);
    m_EQ.g = m_K.e*sin(dO);
    real_type tg = tan(m_K.i/2);
    m_EQ.h = cos(m_K.Omega)/tg;
    m_EQ.k = sin(m_K.Omega)/tg;
    m_EQ.retrograde = true;
    // same physical orbit: L = theta + omega - Omega, M0 and theta0 unchanged
    m_L0 = m_theta0 + atan2(m_EQ.g,m_EQ.f);
    M0_Mdot_grad_eval(); // the cached gradients depend on f, g
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  void
  Astro::make_not_retrograde() {
    if ( !m_EQ.retrograde ) return;
    m_EQ.f = m_K.e*cos(m_K.omega+m_K.Omega);
    m_EQ.g = m_K.e*sin(m_K.omega+m_K.Omega);
    real_type tg = tan(m_K.i/2);
    m_EQ.h = tg*cos(m_K.Omega);
    m_EQ.k = tg*sin(m_K.Omega);
    m_EQ.retrograde = false;
    // same physical orbit: L = theta + omega + Omega, M0 and theta0 unchanged
    m_L0 = m_theta0 + atan2(m_EQ.g,m_EQ.f);
    M0_Mdot_grad_eval(); // the cached gradients depend on f, g
  }

  /*
  //      _                 _     _
  //     | | __ _  ___ ___ | |__ (_) __ _ _ __  ___
  //  _  | |/ _` |/ __/ _ \| '_ \| |/ _` | '_ \/ __|
  // | |_| | (_| | (_| (_) | |_) | | (_| | | | \__ \
  //  \___/ \__,_|\___\___/|_.__/|_|\__,_|_| |_|___/
  */

  void
  Astro::theta0_EQ_gradient( real_type grad[6] ) const {
    real_type f  = m_EQ.f;
    real_type g  = m_EQ.g;
    real_type e  = m_K.e;
    real_type e2 = e*e;

    // theta0 = L0 - arctan(g,f);

    grad[0] = 0;
    if ( e2 > 0 ) {
      grad[1] = g/e2;
      grad[2] = -f/e2;
    } else {
      grad[1] = 0;
      grad[2] = 0;
    }
    grad[3] = 0;
    grad[4] = 0;
    grad[5] = 1;
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  void
  Astro::M0_EQ_gradient( real_type grad[6] ) const {
    real_type f = m_EQ.f;
    real_type g = m_EQ.g;
    real_type e = m_K.e;

    /*\

      E(t) - e*sin(E(t))  = M0 + (t-t0)* Mdot
      e*sinh(H(t)) - H(t) = M0 + (t-t0)* Mdot

      t = t0

      E0 - e*sin(E0)  = M0
      e*sinh(H0) - H0 = M0

      E0 = 2*arctan( sqrt(1-e)/sqrt(1+e) * tan( theta0/2 ) )
      H0 = 2*arctanh( sqrt(e-1)/sqrt(1+e) * tan( theta0/2 ) )

      theta0 = L0 - arctan(g,f);

      M0 = M0( theta0, e ) = M0( L0 - arctan(g,f), sqrt( f^2 + g^2 ) )

    \*/

    real_type theta0_f=0, theta0_g=0, e_f=0, e_g=0;
    if ( e > 0 ) {
      // do not work for e == 0
      e_f      = f/e;
      e_g      = g/e;
      theta0_f = e_g/e;
      theta0_g = -e_f/e;
    }

    grad[0] = 0;
    grad[1] = m_M0_theta0*theta0_f+m_M0_e*e_f;
    grad[2] = m_M0_theta0*theta0_g+m_M0_e*e_g;
    grad[3] = 0;
    grad[4] = 0;
    grad[5] = m_M0_theta0;
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  real_type
  Astro::E0_EQ_gradient( real_type grad[6] ) const {
    real_type E0_values[4];
    mean_anomaly_to_E( m_M0, E0_values, 0 );
    real_type E0 = E0_values[0];

    //
    // M0 = E0 - e*sin(E0),  e = sqrt(f^2+g^2)
    //
    // dM0/d{} = (1-e*cos(E0)) dE0/d{} - sin(E0) de/d{}
    //

    real_type e = m_K.e;
    real_type f = m_EQ.f;
    real_type g = m_EQ.g;

    real_type grad_M0[6];
    M0_EQ_gradient( grad_M0 );

    real_type tmp = 1-e*cos(E0);
    real_type sE  = e > 0 ? sin(E0)/e : 0;

    grad[0] = grad_M0[0]/tmp;
    grad[1] = ( grad_M0[1] + sE*f )/tmp;
    grad[2] = ( grad_M0[2] + sE*g )/tmp;
    grad[3] = grad_M0[3]/tmp;
    grad[4] = grad_M0[4]/tmp;
    grad[5] = grad_M0[5]/tmp;
    return E0;
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  real_type
  Astro::H0_EQ_gradient( real_type grad[6] ) const {
    real_type H_values[4];
    mean_anomaly_to_H( m_M0, H_values, 0 );
    real_type H0 = H_values[0];

    //
    // M = e*sinh(H) - H = sqrt(f^2+g^2)*sinh(H) - H
    //
    // dM0      dMdot                             dH             d sqrt(f^2+g^2)
    // --- + DT ----- = (sqrt(f^2+g^2)*cosh(H)-1) --- -  sinh(H) ---------------
    // d{}       d{}                              d{}                 d{}
    //

    real_type e      = m_K.e;
    real_type tmp    = e*cosh(H0)-1;
    real_type sinhHe = sinh(H0)/e;
    real_type f      = m_EQ.f;
    real_type g      = m_EQ.g;

    real_type grad_M0[6];
    M0_EQ_gradient( grad_M0 );

    grad[0] = grad_M0[0]/tmp;
    grad[1] = ( grad_M0[1] - sinhHe*f )/tmp;
    grad[2] = ( grad_M0[2] - sinhHe*g )/tmp;
    grad[3] = grad_M0[3]/tmp;
    grad[4] = grad_M0[4]/tmp;
    grad[5] = grad_M0[5]/tmp;

    return H0;
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  real_type
  Astro::E_EQ_gradient( real_type t, real_type grad[6] ) const {
    real_type DT = t-m_t0;
    real_type M  = m_M0 + DT * m_Mdot;
    real_type E_values[4];
    mean_anomaly_to_E( M, E_values, 0 );
    real_type E = E_values[0];

    //
    // M = E-e*sin(E) = E - sqrt(f^2+g^2) * E
    //
    // dM0      dMdot                            dE            d sqrt(f^2+g^2)
    // --- + DT ----- = (1-sqrt(f^2+g^2)*cos(E)) --- -  sin(E) ---------------
    // d{}       d{}                             d{}                 d{}
    //

    real_type e     = m_K.e;
    real_type tmp   = 1-e*cos(E);
    real_type sinEe = sin(E)/e;
    real_type f     = m_EQ.f;
    real_type g     = m_EQ.g;

    real_type grad_M0[6];
    M0_EQ_gradient( grad_M0 );

    grad[0] = ( grad_M0[0] + DT*m_Mdot_p           )/tmp;
    grad[1] = ( grad_M0[1] + DT*m_Mdot_f + sinEe*f )/tmp;
    grad[2] = ( grad_M0[2] + DT*m_Mdot_g + sinEe*g )/tmp;
    grad[3] = grad_M0[3]/tmp;
    grad[4] = grad_M0[4]/tmp;
    grad[5] = grad_M0[5]/tmp;

    return E;
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  real_type
  Astro::H_EQ_gradient( real_type t, real_type grad[6] ) const {
    real_type DT = t-m_t0;
    real_type M  = m_M0 + DT * m_Mdot;
    real_type H_values[4];
    mean_anomaly_to_H( M, H_values, 0 );
    real_type H = H_values[0];

    //
    // M = e*sinh(H) - H = sqrt(f^2+g^2)*sinh(H) - H
    //
    // dM0      dMdot                             dH             d sqrt(f^2+g^2)
    // --- + DT ----- = (sqrt(f^2+g^2)*cosh(H)-1) --- -  sinh(H) ---------------
    // d{}       d{}                              d{}                 d{}
    //

    real_type e      = m_K.e;
    real_type tmp    = e*cosh(H)-1;
    real_type sinhHe = sinh(H)/e;
    real_type f      = m_EQ.f;
    real_type g      = m_EQ.g;

    real_type grad_M0[6];
    M0_EQ_gradient( grad_M0 );

    // e*sinh(H) - H = M holds with the sign of M (H is an odd function of M)
    grad[0] = ( grad_M0[0] + DT*m_Mdot_p            )/tmp;
    grad[1] = ( grad_M0[1] + DT*m_Mdot_f - sinhHe*f )/tmp;
    grad[2] = ( grad_M0[2] + DT*m_Mdot_g - sinhHe*g )/tmp;
    grad[3] = grad_M0[3]/tmp;
    grad[4] = grad_M0[4]/tmp;
    grad[5] = grad_M0[5]/tmp;

    return H;
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  //!
  //! Analytic gradient of \f$ L(t;p,f,g,h,k,L_0) \f$ (returns \f$ L(t) \f$).
  //!
  //!  - \f$ \varpi = {\rm atan2}(g,f) \f$, \f$ e = \sqrt{f^2+g^2} \f$,
  //!    \f$ \theta_0 = L_0 - \varpi \f$, \f$ L = \theta + \varpi \f$
  //!  - \f$ M(\theta(t),e) = M_0(\theta_0,e) + (t-t_0)\dot{M}(p,f,g) \f$
  //!  - \f$ \theta_x = (M_{0,x} + (t-t_0)\dot{M}_x - M_e e_x)/M_\theta \f$
  //!
  //! The decomposition has removable \f$ 1/e \f$ singularities: for
  //! \f$ e < \sqrt{\epsilon} \f$ the circular limit
  //! \f$ L = L_0 + \dot{M}(t-t_0) + 2(f\sin L-g\cos L) - 2(f\sin L_0-g\cos L_0) + O(e^2) \f$
  //! is used (both branches have relative error \f$ O(\sqrt{\epsilon}) \f$ there).
  //!
  //! \note previous versions used finite differences and returned \f$ L(t_0) \f$.
  //!
  real_type
  Astro::L_orbital_EQ_gradient( real_type t, real_type grad[6] ) const {
    real_type const DT = t-m_t0;
    real_type const e  = m_K.e;
    real_type const f  = m_EQ.f;
    real_type const g  = m_EQ.g;
    real_type L[4];
    eval_L( t, L, 0 );

    constexpr real_type e_small{ 1.4901161193847656e-08 }; // sqrt(machine epsilon)
    if ( e < e_small ) {
      grad[0] = DT*m_Mdot_p;
      grad[1] = 2*(sin(L[0])-sin(m_L0)) + DT*m_Mdot_f;
      grad[2] = 2*(cos(m_L0)-cos(L[0])) + DT*m_Mdot_g;
      grad[3] = 0;
      grad[4] = 0;
      grad[5] = 1;
      return L[0];
    }

    real_type const e2 = e*e;
    real_type const e_f{ f/e },    e_g{ g/e };
    real_type const varpi_f{ -g/e2 }, varpi_g{ f/e2 };

    real_type grad_M0[6];
    M0_EQ_gradient( grad_M0 );

    real_type M_theta, M_e;
    mean_anomaly_theta_e_derivatives( L[0] - atan2(g,f), e, M_theta, M_e );

    grad[0] = ( grad_M0[0] + DT*m_Mdot_p )/M_theta;
    grad[1] = ( grad_M0[1] + DT*m_Mdot_f - M_e*e_f )/M_theta + varpi_f;
    grad[2] = ( grad_M0[2] + DT*m_Mdot_g - M_e*e_g )/M_theta + varpi_g;
    grad[3] = 0;
    grad[4] = 0;
    grad[5] = grad_M0[5]/M_theta;

    return L[0];
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  void
  Astro::radius_EQ_gradient( real_type t, real_type grad[6] ) const {
    real_type p = m_EQ.p;
    real_type f = m_EQ.f;
    real_type g = m_EQ.g;
    real_type L_grad[6];
    real_type L = L_orbital_EQ_gradient( t, L_grad );

    real_type t1 = cos(L);
    real_type t2 = sin(L);
    real_type t3 = 1/(f * t1 + g * t2 + 1);
    real_type t4 = t3*t3;
    real_type t5 = p * t4;

    grad[0] = t3;
    grad[1] = -t5 * t1;
    grad[2] = -t5 * t2;
    grad[3] = 0;
    grad[4] = 0;
    grad[5] = p * (f * t2 - g * t1) * t4;

    real_type tmp = grad[5];
    grad[0] += tmp * L_grad[0];
    grad[1] += tmp * L_grad[1];
    grad[2] += tmp * L_grad[2];
    grad[3] += tmp * L_grad[3];
    grad[4] += tmp * L_grad[4];
    grad[5]  = tmp * L_grad[5];
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  void
  Astro::absolute_velocity_EQ_gradient( real_type t, real_type grad[6] ) const {
    real_type p = m_EQ.p;
    real_type f = m_EQ.f;
    real_type g = m_EQ.g;
    real_type L_grad[6];
    real_type L = L_orbital_EQ_gradient( t, L_grad );

    real_type t1 = sqrt(m_muS);
    real_type t2 = pow(p, -1.5);
    real_type t3 = sin(L);
    real_type t4 = cos(L);
    real_type t5 = f * f + g * g + 2 * (f * t4 + g * t3) + 1;
    real_type t6 = 1/sqrt(t5);
    real_type t7 = p * t2;

    grad[0] = -t1 * t2 * t5 * t6 / 2;
    grad[1] = t1 * (f + t4) * t7 * t6;
    grad[2] = t1 * (g + t3) * t7 * t6;
    grad[3] = 0;
    grad[4] = 0;
    grad[5] = -t1 * (f * t3 - g * t4) * t7 * t6;

    real_type tmp = grad[5];
    grad[0] += tmp * L_grad[0];
    grad[1] += tmp * L_grad[1];
    grad[2] += tmp * L_grad[2];
    grad[3] += tmp * L_grad[3];
    grad[4] += tmp * L_grad[4];
    grad[5]  = tmp * L_grad[5];
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  void
  Astro::position0_EQ_jacobian( real_type JP[3][6], real_type L0 ) const {
    real_type p = m_EQ.p;
    real_type f = m_EQ.f;
    real_type g = m_EQ.g;
    real_type h = m_EQ.h;
    real_type k = m_EQ.k;
    real_type I = m_EQ.retrograde ? -1 : 1;

    real_type t1  = h * h;
    real_type t2  = k * k;
    real_type t3  = 1 + t1 - t2;
    real_type t4  = cos(L0);
    real_type t5  = sin(L0);
    real_type t6  = t5 * h;
    real_type t7  = 2 * t6;
    real_type t8  = t7 * I;
    real_type t9  = t3 * t4;
    real_type t10 = t8 * k + t9;
    real_type t11 = f * t4;
    real_type t12 = g * t5;
    real_type t13 = 1 + t12 + t11;
    real_type t14 = 1 + t1 + t2;
    real_type t15 = 1 - t1 + t2;
    real_type t16 = 2 * h;
    real_type t17 = t16 * k;
    real_type t18 = t17 * t4;
    real_type t19 = I * t15;
    real_type t20 = -t19 * t5 - t18;
    real_type t21 = 2 * k;
    real_type t22 = -t3 / 2;
    real_type t23 = f * h * k * I + t22 * g;
    real_type t24 = t5*t5;
              t13 = 1 / t13;
              t14 = 1 / t14;
    real_type t25 = t13*t13;
    real_type t26 = t14*t14;
    real_type t27 = 2 * p;
    real_type t28 = p * t10;
    real_type t29 = t28 * t25 * t14;
    real_type t30 = -t19 * f + t17 * g;
    real_type t31 = t20 * p * t25 * t14;
    real_type t32 = k * t4 * I - t6;
    real_type t33 = t27 * t32 * t25 * t14;

    JP[0][0] = t10 * t13 * t14;
    JP[0][1] = -t29 * t4;
    JP[0][2] = -t29 * t5;
    JP[0][3] = -t21 * t20 * p * t13 * t26;
    JP[0][4] = (2 * t6 * I * t3 - 2 * t21 * t4 * (1 + t1)) * p * t13 * t26;
    JP[0][5] = t27 * (t22 * t5 + t23 * t24 + t4 * (h * k * I + t23 * t4)) * t25 * t14;

    JP[1][0] = -t20 * t13 * t14;
    JP[1][1] = t31 * t4;
    JP[1][2] = t31 * t5;
    JP[1][3] = -t27 * (t8 * (1 + t2) - k * t15 * t4) * t13 * t26;
    JP[1][4] = t28 * t16 * t13 * t26;
    JP[1][5] = p * (t4 * (-t30 * t4 + t19) - t5 * (t30 * t5 + t17)) * t25 * t14;

    JP[2][0] = -2 * t32 * t13 * t14;
    JP[2][1] = t33 * t4;
    JP[2][2] = t33 * t5;
    JP[2][3] = -t27 * (-t15 * t5 - t18 * I) * t13 * t26;
    JP[2][4] = -t27 * (t7 * k + t9 * I) * t13 * t26;
    JP[2][5] = t27 * (h * (f * t24 + t4 * (1 + t11)) + (g * (t4*t4) + t5 * (1 + t12)) * I * k) * t25 * t14;
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  void
  Astro::position_EQ_jacobian( real_type t, real_type JP[3][6] ) const {

    real_type L_grad[6];
    real_type L = L_orbital_EQ_gradient( t, L_grad );

    position0_EQ_jacobian( JP, L );

    /*
       P(t,p,f,g,h,k,L(t,p,f,g,h,k,L0,t0))

       /      dP      | 0 \   / dP        dL         \
       | ------------ | 0 | + | -- x --------------  |
       \ d{p,f,g,h,k} | 0 /   \ dL   d{p,f,g,h,k,L0} /

     */

    for ( integer i = 0; i < 3; ++i ) {
      real_type tmp = JP[i][5];
      JP[i][0] += tmp * L_grad[0];
      JP[i][1] += tmp * L_grad[1];
      JP[i][2] += tmp * L_grad[2];
      JP[i][3] += tmp * L_grad[3];
      JP[i][4] += tmp * L_grad[4];
      JP[i][5]  = tmp * L_grad[5];
    }
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  void
  Astro::position_EQ_jacobian_FD( real_type t, real_type JP[3][6] ) const {

    //real_type p = m_EQ.p;
    real_type p  = m_EQ.p;
    real_type f  = m_EQ.f;
    real_type g  = m_EQ.g;
    real_type h  = m_EQ.h;
    real_type k  = m_EQ.k;
    real_type L0 = m_L0;
    bool retrograde = m_EQ.retrograde;

    Astro P,M;

    real_type xp, yp, zp, xm, ym, zm;

    real_type dp = 1e-6*p;
    P.setup_Equinoctial("plus",m_t0,p+dp,f,g,h,k,retrograde,L0,m_muS);
    M.setup_Equinoctial("minus",m_t0,p-dp,f,g,h,k,retrograde,L0,m_muS);
    P.position(t,xp,yp,zp);
    M.position(t,xm,ym,zm);
    JP[0][0] = (xp-xm)/(2*dp);
    JP[1][0] = (yp-ym)/(2*dp);
    JP[2][0] = (zp-zm)/(2*dp);

    real_type df = 1e-7;
    P.setup_Equinoctial("plus",m_t0,p,f+df,g,h,k,retrograde,L0,m_muS);
    M.setup_Equinoctial("minus",m_t0,p,f-df,g,h,k,retrograde,L0,m_muS);
    P.position(t,xp,yp,zp);
    M.position(t,xm,ym,zm);
    JP[0][1] = (xp-xm)/(2*df);
    JP[1][1] = (yp-ym)/(2*df);
    JP[2][1] = (zp-zm)/(2*df);

    real_type dg = 1e-7;
    P.setup_Equinoctial("plus",m_t0,p,f,g+dg,h,k,retrograde,L0,m_muS);
    M.setup_Equinoctial("minus",m_t0,p,f,g-dg,h,k,retrograde,L0,m_muS);
    P.position(t,xp,yp,zp);
    M.position(t,xm,ym,zm);
    JP[0][2] = (xp-xm)/(2*dg);
    JP[1][2] = (yp-ym)/(2*dg);
    JP[2][2] = (zp-zm)/(2*dg);

    real_type dh = 1e-7;
    P.setup_Equinoctial("plus",m_t0,p,f,g,h+dh,k,retrograde,L0,m_muS);
    M.setup_Equinoctial("minus",m_t0,p,f,g,h-dh,k,retrograde,L0,m_muS);
    P.position(t,xp,yp,zp);
    M.position(t,xm,ym,zm);
    JP[0][3] = (xp-xm)/(2*dh);
    JP[1][3] = (yp-ym)/(2*dh);
    JP[2][3] = (zp-zm)/(2*dh);

    real_type dk = 1e-7;
    P.setup_Equinoctial("plus",m_t0,p,f,g,h,k+dk,retrograde,L0,m_muS);
    M.setup_Equinoctial("minus",m_t0,p,f,g,h,k-dk,retrograde,L0,m_muS);
    P.position(t,xp,yp,zp);
    M.position(t,xm,ym,zm);
    JP[0][4] = (xp-xm)/(2*dk);
    JP[1][4] = (yp-ym)/(2*dk);
    JP[2][4] = (zp-zm)/(2*dk);

    real_type dL = 1e-5;
    P.setup_Equinoctial("plus",m_t0,p,f,g,h,k,retrograde,L0+dL,m_muS);
    M.setup_Equinoctial("minus",m_t0,p,f,g,h,k,retrograde,L0-dL,m_muS);
    P.position(t,xp,yp,zp);
    M.position(t,xm,ym,zm);
    JP[0][5] = (xp-xm)/(2*dL);
    JP[1][5] = (yp-ym)/(2*dL);
    JP[2][5] = (zp-zm)/(2*dL);
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  void
  Astro::velocity0_EQ_jacobian( real_type JV[3][6], real_type L0 ) const {
    real_type p = m_EQ.p;
    real_type f = m_EQ.f;
    real_type g = m_EQ.g;
    real_type h = m_EQ.h;
    real_type k = m_EQ.k;
    real_type I = m_EQ.retrograde ? -1 : 1;

    real_type t1  = pow(p, -1.5);
    real_type t2  = sqrt(m_muS);
    real_type t3  = h * h;
    real_type t4  = k * k;
    real_type t5  = 1 + t3 - t4;
    real_type t6  = sin(L0);
    real_type t7  = cos(L0);
    real_type t8  = f + t7;
    real_type t9  = t8 * h;
    real_type t10 = t9 * k;
    real_type t11 = 2;
    real_type t12 = -t10 * t11 * I + g * t5 + t5 * t6;
    real_type t13 = 1 + t3 + t4;
    real_type t14 = p * t1;
    real_type t15 = 1 - t3 + t4;
    real_type t16 = I * t15;
    real_type t17 = g + t6;
    real_type t18 = h * k;
    real_type t19 = t18 * t17;
              t8  = t19 -t16 * t8 / 2;
    real_type t20 = t5 * t7;
    real_type t21 = I * h;
              t18 *= t11;
    real_type t22 = t18 * I;
              t13 = 1/t13;
    real_type t23 = t13*t13;
    real_type t24 = t14 * t2;
    real_type t25 = t24 * t11;
    real_type t26 = k * I;

    JV[0][0] = t1 * t2 * t12 * t13 / 2;
    JV[0][1] = t22 * t14 * t2 * t13;
    JV[0][2] = -t24 * t5 * t13;
    JV[0][3] = -4 * t8 * t14 * t2 * t23 * k;
    JV[0][4] = 4 * t24 * (k * ((t3 + 1) * g + t6 * (t3 + 1)) + t21 * (((1 - k) * (k + 1) + t3) * f + t20) / 2) * t23;
    JV[0][5] = -t24 * (t22 * t6 + t20) * t13;

    JV[1][0] = t8 * t1 * t2 * t13;
    JV[1][1] = t24 * t16 * t13;
    JV[1][2] = -t24 * t18 * t13;
    JV[1][3] = t25 * (-t11 * t21 * ((t4 + 1) * f + t7 * (t4 + 1)) - (g * t4 + t15 * t6 + g * (1 - t3)) * k) * t23;
    JV[1][4] = -t25 * t12 * t23 * h;
    JV[1][5] = t24 * (-t16 * t6 - t18 * t7) * t13;

    JV[2][0] = -t2 * (t26 * t17 + t9) * t1 * t13;
    JV[2][1] = t25 * h * t13;
    JV[2][2] = t26 * t25 * t13;
    JV[2][3] = t24 * (t11 * (f * t15 + t15 * t7) - 4 * t19 * I) * t23;
    JV[2][4] = t25 * (I * t5 * t17 - t10 * t11) * t23;
    JV[2][5] = t25 * (-h * t6 + t26 * t7) * t13;
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  void
  Astro::velocity_EQ_jacobian( real_type t, real_type JV[3][6] ) const {

    real_type L_grad[6];
    real_type L = L_orbital_EQ_gradient( t, L_grad );

    velocity0_EQ_jacobian( JV, L );

    /*
       P(t,p,f,g,h,k,L(t,p,f,g,h,k,L0,t0))

       /      dP      | 0 \   / dP        dL         \
       | ------------ | 0 | + | -- x --------------  |
       \ d{p,f,g,h,k} | 0 /   \ dL   d{p,f,g,h,k,L0} /

     */

    for ( integer i = 0; i < 3; ++i ) {
      real_type tmp = JV[i][5];
      JV[i][0] += tmp * L_grad[0];
      JV[i][1] += tmp * L_grad[1];
      JV[i][2] += tmp * L_grad[2];
      JV[i][3] += tmp * L_grad[3];
      JV[i][4] += tmp * L_grad[4];
      JV[i][5]  = tmp * L_grad[5];
    }

  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  void
  Astro::velocity_EQ_jacobian_FD( real_type t, real_type JP[3][6] ) const {

    //real_type p = m_EQ.p;
    real_type p  = m_EQ.p;
    real_type f  = m_EQ.f;
    real_type g  = m_EQ.g;
    real_type h  = m_EQ.h;
    real_type k  = m_EQ.k;
    real_type L0 = m_L0;
    bool retrograde = m_EQ.retrograde;

    Astro P,M;

    real_type xp, yp, zp, xm, ym, zm;

    real_type dp = 1e-6*p;
    P.setup_Equinoctial("plus",m_t0,p+dp,f,g,h,k,retrograde,L0,m_muS);
    M.setup_Equinoctial("minus",m_t0,p-dp,f,g,h,k,retrograde,L0,m_muS);
    P.velocity(t,xp,yp,zp);
    M.velocity(t,xm,ym,zm);
    JP[0][0] = (xp-xm)/(2*dp);
    JP[1][0] = (yp-ym)/(2*dp);
    JP[2][0] = (zp-zm)/(2*dp);

    real_type df = 1e-7;
    P.setup_Equinoctial("plus",m_t0,p,f+df,g,h,k,retrograde,L0,m_muS);
    M.setup_Equinoctial("minus",m_t0,p,f-df,g,h,k,retrograde,L0,m_muS);
    P.velocity(t,xp,yp,zp);
    M.velocity(t,xm,ym,zm);
    JP[0][1] = (xp-xm)/(2*df);
    JP[1][1] = (yp-ym)/(2*df);
    JP[2][1] = (zp-zm)/(2*df);

    real_type dg = 1e-7;
    P.setup_Equinoctial("plus",m_t0,p,f,g+dg,h,k,retrograde,L0,m_muS);
    M.setup_Equinoctial("minus",m_t0,p,f,g-dg,h,k,retrograde,L0,m_muS);
    P.velocity(t,xp,yp,zp);
    M.velocity(t,xm,ym,zm);
    JP[0][2] = (xp-xm)/(2*dg);
    JP[1][2] = (yp-ym)/(2*dg);
    JP[2][2] = (zp-zm)/(2*dg);

    real_type dh = 1e-7;
    P.setup_Equinoctial("plus",m_t0,p,f,g,h+dh,k,retrograde,L0,m_muS);
    M.setup_Equinoctial("minus",m_t0,p,f,g,h-dh,k,retrograde,L0,m_muS);
    P.velocity(t,xp,yp,zp);
    M.velocity(t,xm,ym,zm);
    JP[0][3] = (xp-xm)/(2*dh);
    JP[1][3] = (yp-ym)/(2*dh);
    JP[2][3] = (zp-zm)/(2*dh);

    real_type dk = 1e-7;
    P.setup_Equinoctial("plus",m_t0,p,f,g,h,k+dk,retrograde,L0,m_muS);
    M.setup_Equinoctial("minus",m_t0,p,f,g,h,k-dk,retrograde,L0,m_muS);
    P.velocity(t,xp,yp,zp);
    M.velocity(t,xm,ym,zm);
    JP[0][4] = (xp-xm)/(2*dk);
    JP[1][4] = (yp-ym)/(2*dk);
    JP[2][4] = (zp-zm)/(2*dk);

    real_type dL = 1e-5;
    P.setup_Equinoctial("plus",m_t0,p,f,g,h,k,retrograde,L0+dL,m_muS);
    M.setup_Equinoctial("minus",m_t0,p,f,g,h,k,retrograde,L0-dL,m_muS);
    P.velocity(t,xp,yp,zp);
    M.velocity(t,xm,ym,zm);
    JP[0][5] = (xp-xm)/(2*dL);
    JP[1][5] = (yp-ym)/(2*dL);
    JP[2][5] = (zp-zm)/(2*dL);
  }

}

/*--------------------------------------------------------------------------*\
 |  Tests for the class AstroLib::Astro                                     |
 |                                                                          |
 |   - equivalent setups (Keplerian, Equinoctial, point/velocity, GC)       |
 |   - kinematics vs a numerical integration of the two-body problem       |
 |   - time derivatives (velocity, acceleration, jerk, L', L'', L''')      |
 |   - autodiff interface                                                   |
 |   - frames, retrograde representation, time_from_L_angle                |
 |   - gradients / Jacobians with respect to (p,f,g,h,k,L0) vs FD           |
\*--------------------------------------------------------------------------*/

#include "astro_test_utils.hh"

#include <algorithm>

using namespace astro_test;
using namespace AstroLib;

namespace {

  // build an Astro from Keplerian elements with a given M0
  Astro
  make_astro( Keplerian const & K, real_type M0, real_type t0 = 1000 ) {
    Astro A("test");
    A.setup_Keplerian( "test", t0, K.a, K.e, K.Omega, K.omega, K.i, M0, muS );
    return A;
  }

  // the orbits used by most tests (elliptic + hyperbolic)
  std::vector<Astro>
  sample_astro( bool with_hyperbolic, int n_random = 12 ) {
    std::vector<Astro> v;
    int idx = 0;
    for ( Keplerian const & K : sample_keplerian( with_hyperbolic, n_random ) ) {
      real_type M0 = K.e < 1 ? -2.5 + 0.7*(idx%8) : -1.5 + 0.5*(idx%7);
      v.push_back( make_astro( K, M0 ) );
      ++idx;
    }
    return v;
  }

  // time span where the tests are performed
  real_type
  time_scale( Astro const & A ) {
    return A.e_orbital() < 1 ? A.period() : 2*m_pi/std::abs(A.mean_anomaly(1)-A.mean_anomaly(0));
  }

  std::vector<real_type>
  sample_times( Astro const & A, int n = 9 ) {
    real_type T = time_scale(A);
    std::vector<real_type> ts;
    // hyperbolic: stay in a moderate range of mean anomaly
    real_type span = A.e_orbital() < 1 ? 2.7*T : 0.3*T;
    for ( int i = 0; i < n; ++i ) ts.push_back( A.t0_orbital() - span/2 + span*i/(n-1) + 0.0123*T );
    return ts;
  }

  dvec3_t pos( Astro const & A, real_type t ) { dvec3_t P; A.position(t,P); return P; }
  dvec3_t vel( Astro const & A, real_type t ) { dvec3_t V; A.velocity(t,V); return V; }
  dvec3_t acc( Astro const & A, real_type t ) { dvec3_t V; A.acceleration(t,V); return V; }
  dvec3_t jrk( Astro const & A, real_type t ) { dvec3_t V; A.jerk(t,V); return V; }

  // RK4 integration of the Cartesian two-body problem (odeXYZ, no thrust)
  void
  rk4_two_body( dvec3_t & P, dvec3_t & V, real_type T, int N ) {
    real_type Z[6] = { P(0), P(1), P(2), V(0), V(1), V(2) };
    real_type h = T/N;
    for ( int n = 0; n < N; ++n ) {
      real_type k1[6], k2[6], k3[6], k4[6], Y[6];
      odeXYZ( 0, 0, 0, 1, muS, Z, k1 );
      for ( int i = 0; i < 6; ++i ) Y[i] = Z[i] + h/2*k1[i];
      odeXYZ( 0, 0, 0, 1, muS, Y, k2 );
      for ( int i = 0; i < 6; ++i ) Y[i] = Z[i] + h/2*k2[i];
      odeXYZ( 0, 0, 0, 1, muS, Y, k3 );
      for ( int i = 0; i < 6; ++i ) Y[i] = Z[i] + h*k3[i];
      odeXYZ( 0, 0, 0, 1, muS, Y, k4 );
      for ( int i = 0; i < 6; ++i ) Z[i] += h/6*(k1[i]+2*k2[i]+2*k3[i]+k4[i]);
    }
    P << Z[0], Z[1], Z[2];
    V << Z[3], Z[4], Z[5];
  }

  // ---------------------------------------------------------------------------

  void
  test_setups() {
    for ( Astro const & A : sample_astro(true) ) {
      Keplerian   const & K  = A.get_K();
      Equinoctial const & EQ = A.get_EQ();

      // accessors
      check_close( A.a_orbital(), K.a, 0.0, "a accessor" );
      check_close( A.p_orbital(), EQ.p, 0.0, "p accessor" );
      check( A.retrograde() == EQ.retrograde, "retrograde accessor" );
      check( A.name() == "test", "name" );
      check( A.info().find("test") != std::string::npos, "info contains the name" );
      check( A.check_for_consistency(), "valid orbit is consistent" );
      check( A.check_parameters(EQ), "check_parameters" );
      real_type e_, a_, i_, O_, o_, p_, f_, g_, h_, k_;
      A.get_Keplerian_orbital( e_, a_, i_, O_, o_ );
      A.get_Equinoctial_orbital( p_, f_, g_, h_, k_ );
      check( e_ == K.e && a_ == K.a && i_ == K.i && O_ == K.Omega && o_ == K.omega, "get_Keplerian_orbital" );
      check( p_ == EQ.p && f_ == EQ.f && g_ == EQ.g && h_ == EQ.h && k_ == EQ.k, "get_Equinoctial_orbital" );

      // mean motion
      real_type n = std::sqrt(muS/power3(std::abs(K.a)));
      check_close( A.mean_anomaly(A.t0_orbital()+1)-A.mean_anomaly(A.t0_orbital()), n, 1e-12, "mean motion" );
      if ( K.e < 1 ) check_close( A.period(), 2*m_pi/n, 1e-12, "period" );
      check_close( A.orbit_energy(), -muS/(2*K.a), 1e-12, "orbit energy" );

      // L0 consistent with position at t0
      dvec3_t P0 = pos(A,A.t0_orbital()), PL;
      A.position_by_L( A.L0_orbital(), PL );
      check_vec( P0, PL, 1e-12, "position(t0) == position_by_L(L0)" );

      // equivalent setups give the same trajectory
      Astro B, C, D, E;
      B.setup_Equinoctial( "B", A.t0_orbital(), EQ.p, EQ.f, EQ.g, EQ.h, EQ.k, EQ.retrograde, A.L0_orbital(), muS );
      C.setup( "C", A.t0_orbital(), K, A.M0_orbital(), muS );
      D.setup( "D", A.t0_orbital(), EQ, A.L0_orbital(), muS );
      real_type t1 = A.t0_orbital() + 0.37*time_scale(A);
      E.setup_using_point_and_velocity( "E", pos(A,t1), vel(A,t1), muS, t1 );
      check( E.name() == "E", "setup_using_point_and_velocity sets the name" );
      for ( real_type t : sample_times(A,5) ) {
        dvec3_t P = pos(A,t), V = vel(A,t);
        check_vec( pos(B,t), P, 1e-10, "setup_Equinoctial same position" );
        check_vec( vel(B,t), V, 1e-10, "setup_Equinoctial same velocity" );
        check_vec( pos(C,t), P, 1e-12, "setup(K) same position" );
        check_vec( pos(D,t), P, 1e-10, "setup(EQ) same position" );
        check_vec( pos(E,t), P, 1e-9,  "setup_using_point_and_velocity same position" );
        check_vec( vel(E,t), V, 1e-9,  "setup_using_point_and_velocity same velocity" );
      }

      // GenericContainer setup (Keplerian and Equinoctial, retrograde as bool/int)
      GenericContainer gk, ge, gi;
      gk["name"] = "GK"; gk["t0"] = A.t0_orbital(); gk["a"] = K.a; gk["e"] = K.e;
      gk["Omega"] = K.Omega; gk["omega"] = K.omega; gk["i"] = K.i; gk["M0"] = A.M0_orbital(); gk["muS"] = muS;
      ge["name"] = "GE"; ge["t0"] = A.t0_orbital(); ge["p"] = EQ.p; ge["f"] = EQ.f; ge["g"] = EQ.g;
      ge["h"] = EQ.h; ge["k"] = EQ.k; ge["retrograde"] = EQ.retrograde; ge["L"] = A.L0_orbital(); ge["muS"] = muS;
      gi = ge; gi["retrograde"] = GC_namespace::int_type(EQ.retrograde ? 1 : 0);
      Astro G1, G2, G3;
      G1.setup( gk ); G2.setup( ge ); G3.setup( gi );
      check( G1.name() == "GK" && G2.name() == "GE", "GC setup names" );
      real_type t = A.t0_orbital() + 0.11*time_scale(A);
      check_vec( pos(G1,t), pos(A,t), 1e-12, "GC Keplerian setup" );
      check_vec( pos(G2,t), pos(A,t), 1e-10, "GC Equinoctial setup (bool)" );
      check_vec( pos(G3,t), pos(A,t), 1e-10, "GC Equinoctial setup (int)" );

      // copy / move
      Astro cpy(A), asg; asg = A;
      Astro mv(std::move(cpy));
      check_vec( pos(mv,t), pos(A,t), 0.0, "copy+move constructor" );
      check_vec( pos(asg,t), pos(A,t), 0.0, "copy assignment" );
    }
    // consistency check of hyperbolic L0 beyond the asymptote, with revolutions
    {
      Astro H;
      H.setup_Equinoctial( "H", 0, 1.0, 1.5, 0.0, 0.1, 0.2, false, 0.3, muS );
      check( H.check_for_consistency(), "hyperbolic: L0 inside asymptotes" );
      H.setup_Equinoctial( "H", 0, 1.0, 1.5, 0.0, 0.1, 0.2, false, 0.3+4*m_pi, muS );
      check( H.check_for_consistency(), "hyperbolic: L0 inside asymptotes (+2 revolutions)" );
      check( !check_EQ_for_consistency( 1.0, 1.5, 0.0, 0.1, 0.2, 2.6 ), "hyperbolic: L0 beyond asymptote" );
      check( !check_EQ_for_consistency( -1.0, 0.1, 0.0, 0.1, 0.2, 0.0 ), "p<0 inconsistent" );
      check( !check_EQ_for_consistency( 1.0, 0.1, 0.0, 0.9, 0.9, 0.0 ), "h^2+k^2>1 inconsistent" );
    }
    expect_throw( "setup_Equinoctial with p<=0", []{ Astro X; X.setup_Equinoctial("X",0,-1,0,0,0,0,false,0,muS); } );
  }

  // ---------------------------------------------------------------------------

  void
  test_kinematics_vs_integration() {
    for ( Astro const & A : sample_astro(true,6) ) {
      real_type T  = time_scale(A);
      real_type t0 = A.t0_orbital() + 0.05*T;
      real_type dt = A.e_orbital() < 1 ? 0.8*T : 0.1*T;
      dvec3_t P = pos(A,t0), V = vel(A,t0);
      rk4_two_body( P, V, dt, 40000 );
      check_vec( pos(A,t0+dt), P, 1e-8, fmt::format("Kepler propagation == RK4 position (e={})",A.e_orbital()) );
      check_vec( vel(A,t0+dt), V, 1e-8, fmt::format("Kepler propagation == RK4 velocity (e={})",A.e_orbital()) );
    }
  }

  // ---------------------------------------------------------------------------

  void
  test_time_derivatives() {
    for ( Astro const & A : sample_astro(true) ) {
      for ( real_type t : sample_times(A,7) ) {
        dvec3_t P = pos(A,t), V = vel(A,t), Ac = acc(A,t), J = jrk(A,t);
        // FD step proportional to the local time scale r/|v|
        real_type h = 1e-3*P.norm()/V.norm();
        check_vec( diff5( [&](real_type s){ return pos(A,s); }, t, h ), V,  1e-8, "velocity = dP/dt" );
        check_vec( diff5( [&](real_type s){ return vel(A,s); }, t, h ), Ac, 1e-8, "acceleration = dV/dt" );
        check_vec( Ac, -muS*P/power3(P.norm()), 1e-11, "acceleration = -mu r/|r|^3" );
        check_vec( diff5( [&](real_type s){ return acc(A,s); }, t, h ), J,  1e-7, fmt::format("jerk = dA/dt (e={})",A.e_orbital()) );

        // single component versions and overloads
        check_close( A.x_acceleration(t), Ac(0), 1e-15, "x_acceleration" );
        check_close( A.y_acceleration(t), Ac(1), 1e-15, "y_acceleration" );
        check_close( A.z_acceleration(t), Ac(2), 1e-15, "z_acceleration" );
        check_close( A.x_jerk(t), J(0), 1e-15, "x_jerk" );
        check_close( A.y_jerk(t), J(1), 1e-15, "y_jerk" );
        check_close( A.z_jerk(t), J(2), 1e-15, "z_jerk" );
        real_type x, y, z, a3[3];
        A.position( t, x, y, z ); check_vec( dvec3_t(x,y,z), P, 0.0, "position(x,y,z)" );
        A.position( t, a3 );      check_vec( dvec3_t(a3[0],a3[1],a3[2]), P, 0.0, "position(P[3])" );
        A.velocity( t, a3 );      check_vec( dvec3_t(a3[0],a3[1],a3[2]), V, 0.0, "velocity(V[3])" );
        A.acceleration( t, a3 );  check_vec( dvec3_t(a3[0],a3[1],a3[2]), Ac, 0.0, "acceleration(A[3])" );
        A.jerk( t, a3 );          check_vec( dvec3_t(a3[0],a3[1],a3[2]), J, 0.0, "jerk(J[3])" );
        dvec3_t P2, V2;
        A.position_and_velocity( t, P2, V2 );
        check_vec( P2, P, 1e-15, "position_and_velocity P" );
        check_vec( V2, V, 1e-15, "position_and_velocity V" );

        // scalar quantities
        check_close( A.radius(t), P.norm(), 1e-13, "radius" );
        check_close( A.absolute_velocity(t), V.norm(), 1e-13, "absolute velocity" );
        check_close( V.squaredNorm()/2 - muS/P.norm(), A.orbit_energy(), 1e-10, "energy conservation" );

        // L and its derivatives (L_orbital(t0,dt) is continuous in dt)
        real_type Lv[4];
        A.eval_L( t, Lv, 3 );
        auto Lc = [&]( real_type s ) { return A.L_orbital( t, s-t ); };
        check_angle( Lv[0], A.L_orbital(t), 1e-14, "eval_L L" );
        check_close( Lv[1], diff5( Lc, t, h ), 1e-8, "L' (FD)" );
        check_close( Lv[1], A.L_orbital_D(t), 1e-15, "L_orbital_D" );
        check_close( Lv[2], diff5( [&](real_type s){ return A.L_orbital_D(s); }, t, h ), 1e-7, fmt::format("L'' (FD) e={}",A.e_orbital()) );
        check_close( Lv[2], A.L_orbital_DD(t), 1e-15, "L_orbital_DD" );
        check_close( Lv[3], diff5( [&](real_type s){ return A.L_orbital_DD(s); }, t, h ), 1e-6, fmt::format("L''' (FD) e={}",A.e_orbital()) );

        // E/H and derivatives
        real_type Ev[4];
        A.eval_E( t, Ev, 3 );
        auto Ec = [&]( real_type s ) { real_type X[4]; A.eval_E( s, X, 0 ); return t + angle_diff(X[0],Ev[0]) ; };
        auto E1 = [&]( real_type s ) { real_type X[4]; A.eval_E( s, X, 1 ); return X[1]; };
        auto E2 = [&]( real_type s ) { real_type X[4]; A.eval_E( s, X, 2 ); return X[2]; };
        check_close( Ev[1], diff5( Ec, t, h ), 1e-8, "E' (FD)" );
        check_close( Ev[2], diff5( E1, t, h ), 1e-7, "E'' (FD)" );
        check_close( Ev[3], diff5( E2, t, h ), 1e-6, fmt::format("E''' (FD) e={}",A.e_orbital()) );
        if ( A.e_orbital() < 1 ) {
          check_angle( Ev[0], A.E_angle(t), 1e-14, "E_angle" );
          check_angle( Ev[0]-A.e_orbital()*std::sin(Ev[0]), A.mean_anomaly(t), 1e-11, "Kepler equation in eval_E" );
        } else {
          check_close( Ev[0], A.H_angle(t), 1e-14, "H_angle" );
          check_close( A.e_orbital()*std::sinh(Ev[0])-Ev[0], A.mean_anomaly(t), 1e-11, "hyperbolic Kepler equation in eval_E" );
        }

        // true anomaly
        check_angle( A.true_anomaly(t), Lv[0]-std::atan2(A.g_orbital(),A.f_orbital()), 1e-12, "true anomaly" );
        check_angle( A.L_from_true_anomaly( A.true_anomaly(t) ), Lv[0], 1e-12, "L_from_true_anomaly" );

        // radius as function of L
        real_type L = Lv[0];
        check_close( A.radius_by_L(L), P.norm(), 1e-13, "radius_by_L" );
        real_type hL = 1e-3*(1-std::min(A.e_orbital(),0.99)); // r(L) is steep for e -> 1
        check_close( A.radius_by_L_D(L),  diff5( [&](real_type s){ return A.radius_by_L(s); }, L, hL ), 1e-8, "radius_by_L_D" );
        check_close( A.radius_by_L_DD(L), diff5( [&](real_type s){ return A.radius_by_L_D(s); }, L, hL ), 1e-8, "radius_by_L_DD" );
        check_close( A.absolute_velocity_by_angle(L), V.norm(), 1e-13, "absolute_velocity_by_angle" );
      }
    }
  }

  // ---------------------------------------------------------------------------

  void
  test_autodiff() {
    using autodiff::dual1st;
    using autodiff::dual2nd;
    using autodiff::detail::val;
    for ( Astro const & A : sample_astro(true,6) ) {
      for ( real_type t : sample_times(A,5) ) {
        dvec3_t P = pos(A,t), V = vel(A,t), Ac = acc(A,t), J = jrk(A,t);

        // first order: t is the independent variable
        dual1st t1 = t; t1.grad = 1;
        dual1st x1 = A.x_position(t1), y1 = A.y_position(t1), z1 = A.z_position(t1);
        check_vec( dvec3_t(val(x1),val(y1),val(z1)), P, 1e-15, "dual1st position value" );
        check_vec( dvec3_t(val(x1.grad),val(y1.grad),val(z1.grad)), V, 1e-14, "dual1st position derivative" );
        dual1st vx1 = A.x_velocity(t1), vy1 = A.y_velocity(t1), vz1 = A.z_velocity(t1);
        check_vec( dvec3_t(val(vx1),val(vy1),val(vz1)), V, 1e-15, "dual1st velocity value" );
        check_vec( dvec3_t(val(vx1.grad),val(vy1.grad),val(vz1.grad)), Ac, 1e-13, "dual1st velocity derivative" );

        // second order
        dual2nd t2 = t; t2.grad = 1; t2.grad.grad = 0; t2.val.grad = 1;
        dual2nd x2 = A.x_position(t2), y2 = A.y_position(t2), z2 = A.z_position(t2);
        check_vec( dvec3_t(val(x2),val(y2),val(z2)), P, 1e-15, "dual2nd position value" );
        check_vec( dvec3_t(val(x2.grad),val(y2.grad),val(z2.grad)), V, 1e-14, "dual2nd position 1st derivative" );
        check_vec( dvec3_t(val(x2.grad.grad),val(y2.grad.grad),val(z2.grad.grad)), Ac, 1e-12, "dual2nd position 2nd derivative" );
        dual2nd vx2 = A.x_velocity(t2), vy2 = A.y_velocity(t2), vz2 = A.z_velocity(t2);
        check_vec( dvec3_t(val(vx2.grad),val(vy2.grad),val(vz2.grad)), Ac, 1e-13, "dual2nd velocity 1st derivative" );
        check_vec( dvec3_t(val(vx2.grad.grad),val(vy2.grad.grad),val(vz2.grad.grad)), J, 1e-12, "dual2nd velocity 2nd derivative" );

        // chain rule through a nonlinear map of the time: s -> t = s^2
        real_type s = std::sqrt(std::abs(t));
        if ( t > 0 ) {
          dual2nd sd = s; sd.grad = 1; sd.val.grad = 1;
          dual2nd tt = sd*sd;
          dual2nd xx = A.x_position(tt);
          // d/ds x(s^2) = 2 s x'(t),  d2/ds2 = 2 x'(t) + 4 s^2 x''(t)
          check_close( val(xx.grad), 2*s*V(0), 1e-12, "chain rule 1st derivative" );
          check_close( val(xx.grad.grad), 2*V(0)+4*s*s*Ac(0), 1e-10, "chain rule 2nd derivative" );
        }

        // radius_by_L
        real_type L = A.L_orbital(t);
        dual2nd Ld = L; Ld.grad = 1; Ld.val.grad = 1;
        dual2nd rd = A.radius_by_L<2>( Ld );
        check_close( val(rd), A.radius_by_L(L), 1e-15, "radius_by_L dual value" );
        check_close( val(rd.grad), A.radius_by_L_D(L), 1e-14, "radius_by_L dual 1st" );
        check_close( val(rd.grad.grad), A.radius_by_L_DD(L), 1e-14, "radius_by_L dual 2nd" );
      }
    }
  }

  // ---------------------------------------------------------------------------

  // ---------------------------------------------------------------------------
  //  gradients with respect to (p,f,g,h,k,L0)
  // ---------------------------------------------------------------------------

  //! returns a copy of A with the equinoctial parameter `i` perturbed by `d`
  Astro
  perturbed( Astro const & A, int i, real_type d ) {
    real_type x[6] = { A.p_orbital(), A.f_orbital(), A.g_orbital(), A.h_orbital(), A.k_orbital(), A.L0_orbital() };
    x[i] += d;
    Astro B;
    B.setup_Equinoctial( "B", A.t0_orbital(), x[0], x[1], x[2], x[3], x[4], A.retrograde(), x[5], A.get_muS() );
    return B;
  }

  //! FD step: smaller for e -> 1 where the derivatives grow like 1/(1-e)
  real_type step( Astro const & A, int i ) {
    real_type sc = std::clamp( 10*std::abs(1-A.e_orbital()), 0.05, 1.0 );
    return i == 0 ? 1e-4*sc*A.p_orbital() : 1e-4*sc;
  }

  //! FD gradient of a scalar function of the orbit; `angle` unwraps 2pi jumps
  template <typename FUN>
  void
  fd_gradient( Astro const & A, FUN && q, real_type grad[6], bool angle ) {
    real_type q0 = q(A);
    for ( int i = 0; i < 6; ++i ) {
      real_type h = step(A,i);
      auto qi = [&]( real_type d ) {
        real_type v = q( perturbed(A,i,d) );
        return angle ? q0 + angle_diff(v,q0) : v;
      };
      grad[i] = diff5( qi, 0.0, h );
    }
  }

  void
  check_grad( real_type const G[6], real_type const GF[6], real_type tol, std::string_view what ) {
    real_type nrm = 0;
    for ( int i = 0; i < 6; ++i ) nrm = std::max( nrm, std::abs(GF[i]) );
    char const * nm[] = { "p", "f", "g", "h", "k", "L0" };
    for ( int i = 0; i < 6; ++i )
      check( std::abs(G[i]-GF[i]) <= tol*(1+nrm),
             fmt::format( "{} d/d{}: analytic {:.12g} vs FD {:.12g}", what, nm[i], G[i], GF[i] ) );
  }

  void
  test_frames_and_retrograde() {
    for ( Astro const & A : sample_astro(true) ) {
      real_type N[3];
      A.normal( N );
      real_type t = A.t0_orbital() + 0.2*time_scale(A);
      dvec3_t P = pos(A,t), V = vel(A,t);
      check_vec( dvec3_t(N[0],N[1],N[2]), P.cross(V).normalized(), 1e-12, "normal" );

      real_type F[3][3], f[3], g[3], w[3];
      A.ellipse_frame( F );
      equinoctial_to_reference( A.get_EQ(), f, g, w );
      for ( int j = 0; j < 3; ++j ) {
        check_close( F[0][j], f[j], 1e-15, "ellipse_frame row 0 = f" );
        check_close( F[1][j], g[j], 1e-15, "ellipse_frame row 1 = g" );
        check_close( F[2][j], w[j], 1e-15, "ellipse_frame row 2 = w" );
      }

      real_type M[3][3];
      A.local_frame( t, M );
      dvec3_t Dr, Dt, Dn;
      point_and_velocity_to_Frenet_RTN( P, V, Dr, Dt, Dn );
      check_vec( dvec3_t(M[0][0],M[0][1],M[0][2]), Dr, 1e-12, "local_frame row 0 = r" );
      check_vec( dvec3_t(M[1][0],M[1][1],M[1][2]), Dt, 1e-12, "local_frame row 1 = t" );
      check_vec( dvec3_t(M[2][0],M[2][1],M[2][2]), Dn, 1e-12, "local_frame row 2 = n" );

      check_close( A.periapsis(), A.a_orbital()*(1-A.e_orbital()), 1e-14, "periapsis" );
      if ( A.e_orbital() < 1 ) check_close( A.apoapsis(), A.a_orbital()*(1+A.e_orbital()), 1e-14, "apoapsis" );
      real_type lp = A.latitude_of_periapsis(), la = A.latitude_of_apoapsis();
      check_angle( la, lp + m_pi, 1e-13, "apoapsis opposite to periapsis" );
      check_angle( lp, A.omega_orbital()+A.Omega_orbital(), 1e-13, "latitude_of_periapsis" );

      // change representation: the physical orbit must not change
      if ( std::sin(A.i_orbital()) > 0.05 ) {
        Astro B(A);
        if ( A.retrograde() ) B.make_not_retrograde(); else B.make_retrograde();
        check( B.retrograde() != A.retrograde(), "representation changed" );
        // NB: the alternative representation has h^2+k^2 >= 1, which
        //     check_for_consistency() rejects by design.
        for ( real_type tt : sample_times(A,5) ) {
          check_vec( pos(B,tt), pos(A,tt), 1e-10, "make_(not_)retrograde same position" );
          check_vec( vel(B,tt), vel(A,tt), 1e-10, "make_(not_)retrograde same velocity" );
        }
        dvec3_t PL, P0 = pos(B,B.t0_orbital());
        B.position_by_L( B.L0_orbital(), PL );
        check_vec( PL, P0, 1e-10, "make_(not_)retrograde updates L0" );
        // gradient of the changed representation (uses the cached Mdot_f, ...)
        // (done once: setup_Equinoctial warns for h^2+k^2 > 1)
        static bool done = false;
        if ( !done && A.e_orbital() > 0.1 && A.e_orbital() < 1 ) {
          done = true;
          real_type G[6], GF[6];
          real_type tg = B.t0_orbital() + 0.3*time_scale(B);
          B.L_orbital_EQ_gradient( tg, G );
          fd_gradient( B, [tg]( Astro const & X ) { return X.L_orbital(tg); }, GF, true );
          check_grad( G, GF, 1e-7, "L(t) gradient after make_(not_)retrograde" );
        }
        Astro C(B);
        if ( B.retrograde() ) C.make_not_retrograde(); else C.make_retrograde();
        check_close( C.f_orbital(), A.f_orbital(), 1e-12, "back to the original f" );
        check_close( C.h_orbital(), A.h_orbital(), 1e-12, "back to the original h" );
        check_angle( C.L0_orbital(), A.L0_orbital(), 1e-12, "back to the original L0" );
      }
    }
  }

  // ---------------------------------------------------------------------------

  //! valid true longitudes for the orbit (hyperbolic: below the asymptote)
  std::vector<real_type>
  sample_L( Astro const & A ) {
    real_type w = std::atan2( A.g_orbital(), A.f_orbital() );
    std::vector<real_type> v;
    if ( A.e_orbital() < 1 ) {
      for ( real_type L : { -3.0, -1.2, 0.0, 0.4, 2.0, 3.1, 5.5, 9.0 } ) v.push_back( L );
    } else {
      real_type tmax = theta_infinity( A.e_orbital() );
      for ( real_type x : { -0.8, -0.4, 0.0, 0.3, 0.7 } ) v.push_back( w + x*tmax );
    }
    return v;
  }

  //!
  //! Astro::local_frame_by_L: rows (r, t, n) of the RTN frame at the true
  //! longitude L: orthonormal and right handed, equal to the RTN frame of the
  //! state at L (equinoctial_to_Frenet_RTN, from the Cartesian state) and to
  //! local_frame(t) when L = L_orbital(t); r and t rotate about the constant
  //! normal n (finite differences in L).
  //!
  void
  test_local_frame_by_L() {
    for ( Astro const & A : sample_astro(true) ) {
      Equinoctial const & EQ = A.get_EQ();
      real_type N[3];
      A.normal( N );
      dvec3_t Nv( N[0], N[1], N[2] );
      std::string tag = fmt::format( "(e={:.3},retro={})", A.e_orbital(), A.retrograde() );

      auto frame = [&]( real_type L ) {
        real_type M[3][3];
        A.local_frame_by_L( L, M );
        Eigen::Matrix<real_type,3,3> R;
        for ( int i = 0; i < 3; ++i ) for ( int j = 0; j < 3; ++j ) R(i,j) = M[i][j];
        return R;
      };

      for ( real_type L : sample_L(A) ) {
        Eigen::Matrix<real_type,3,3> R = frame(L);
        check( (R*R.transpose()-Eigen::Matrix<real_type,3,3>::Identity()).norm() < 1e-14, "local_frame_by_L orthonormal "+tag );
        check_close( R.determinant(), 1.0, 1e-14, "local_frame_by_L right handed "+tag );

        dvec3_t Er, Et, En;
        equinoctial_to_Frenet_RTN( EQ, L, Er, Et, En );
        check_vec( R.row(0).transpose(), Er, 1e-11, "local_frame_by_L row 0 = r "+tag );
        check_vec( R.row(1).transpose(), Et, 1e-11, "local_frame_by_L row 1 = t "+tag );
        check_vec( R.row(2).transpose(), En, 1e-11, "local_frame_by_L row 2 = n "+tag );

        real_type P[3], V[3];
        equinoctial_to_point_and_velocity( EQ, L, A.get_muS(), P, V );
        dvec3_t Dr, Dt, Dn;
        point_and_velocity_to_Frenet_RTN( dvec3_t(P[0],P[1],P[2]), dvec3_t(V[0],V[1],V[2]), Dr, Dt, Dn );
        check_vec( R.row(0).transpose(), Dr, 1e-11, "local_frame_by_L r = P/|P| "+tag );
        check_vec( R.row(1).transpose(), Dt, 1e-11, "local_frame_by_L t along motion "+tag );
        check_vec( R.row(2).transpose(), Nv, 1e-11, "local_frame_by_L n = orbit normal "+tag );

        // periodic in L (elliptic orbits)
        if ( A.e_orbital() < 1 ) {
          Eigen::Matrix<real_type,3,3> R2 = frame( L + m_2pi );
          check( (R2-R).norm() < 1e-12, "local_frame_by_L 2pi periodic "+tag );
        }
        // n constant, d r/dL = s t, d t/dL = -s r (s = +1 prograde in L)
        Eigen::Matrix<real_type,3,3> dR = diff5( frame, L, 1e-3 );
        real_type s = dR.row(0).dot(R.row(1)) > 0 ? 1 : -1;
        check( dR.row(2).norm() < 1e-9, "local_frame_by_L: n constant in L "+tag );
        check( (dR.row(0)-s*R.row(1)).norm() < 1e-8 && (dR.row(1)+s*R.row(0)).norm() < 1e-8,
               "local_frame_by_L: rotation about n "+tag );
      }

      // same as local_frame(t) at L = L_orbital(t)
      for ( real_type t : sample_times(A,5) ) {
        real_type M1[3][3], M2[3][3];
        A.local_frame( t, M1 );
        A.local_frame_by_L( A.L_orbital(t), M2 );
        real_type d = 0;
        for ( int i = 0; i < 3; ++i ) for ( int j = 0; j < 3; ++j ) d = std::max( d, std::abs(M1[i][j]-M2[i][j]) );
        check( d < 1e-14, "local_frame(t) == local_frame_by_L(L(t)) "+tag );
      }
    }
  }

  //!
  //! Astro::M0_Mdot_grad_eval is protected (it is called by the setups): it is
  //! tested through its public effects, the mean motion
  //! Mdot = sqrt(mu) |a|^(-3/2) (period, mean_anomaly slope), its derivatives
  //! (compared with the analytic formulas by differences of the slope of
  //! mean_anomaly over perturbed orbits) and the gradients of M0 (see also
  //! test_gradients).
  //!
  void
  test_mean_motion() {
    for ( Astro const & A : sample_astro(true) ) {
      real_type a    = std::abs( A.a_orbital() );
      real_type Mdot = std::sqrt( A.get_muS()/(a*a*a) );
      real_type dt   = 0.37*time_scale(A);
      real_type slope = ( A.mean_anomaly(A.t0_orbital()+dt) - A.mean_anomaly(A.t0_orbital()) )/dt;
      check_close( slope, Mdot, 1e-12, "mean motion = sqrt(mu/|a|^3)" );
      if ( A.e_orbital() < 1 ) check_close( A.period(), m_2pi/Mdot, 1e-14, "period = 2 pi / Mdot" );

      // derivatives of Mdot with respect to p, f, g (prograde representation only:
      // setup_Equinoctial warns when h^2+k^2 > 1)
      if ( A.retrograde() ) continue;
      real_type e2 = A.f_orbital()*A.f_orbital()+A.g_orbital()*A.g_orbital();
      real_type an[3] = { -1.5*Mdot/A.p_orbital(),
                          -3*Mdot*A.f_orbital()/(1-e2),
                          -3*Mdot*A.g_orbital()/(1-e2) };
      for ( int i = 0; i < 3; ++i ) {
        auto q = [&]( real_type d ) {
          Astro B = perturbed( A, i, d );
          return B.mean_anomaly(B.t0_orbital()+1) - B.mean_anomaly(B.t0_orbital());
        };
        real_type fd = diff5( q, 0.0, step(A,i) );
        check( std::abs(fd-an[i]) <= 1e-6*(std::abs(an[i])+Mdot*1e-3),
               fmt::format( "dMdot/d{} (e={:.3}): {:.10g} vs FD {:.10g}", "pfg"[i], A.e_orbital(), an[i], fd ) );
      }
    }
  }

  // ---------------------------------------------------------------------------

  void
  test_time_from_L() {
    for ( Astro const & A : sample_astro(false) ) {
      real_type T = A.period();
      for ( real_type tbase : { A.t0_orbital() - 3.3*T, A.t0_orbital(), A.t0_orbital() + 5.7*T } ) {
        for ( real_type L : { -7.0, -1.0, 0.0, 0.5, 2.0, 3.5, 6.0, 13.0 } ) {
          real_type t = A.time_from_L_angle( tbase, L );
          check( t >= tbase - 1e-9*T && t <= tbase + T*(1+1e-12), "time_from_L_angle in [tbase,tbase+T]" );
          check_angle( A.L_orbital(t), L, 1e-9, "L(time_from_L_angle(L)) == L" );
        }
      }
      // revolutions
      real_type t0 = A.t0_orbital() + 0.1*T;
      real_type L0 = A.L_orbital(t0);
      for ( int k : { -3, -1, 0, 1, 2, 7 } ) {
        check_close( A.L_orbital( t0, k*T ), L0 + k*m_pi*2, 1e-10, "L_orbital(t0,k*T) = L0 + 2 pi k" );
        check( A.number_of_revolution( t0 + k*T ) - A.number_of_revolution(t0) == k, "number_of_revolution" );
      }
      // monotone and consistent modulo 2pi
      real_type Lprev = A.L_orbital( t0, -2*T );
      for ( real_type dt = -2*T; dt <= 2*T; dt += T/37 ) {
        real_type Ld = A.L_orbital( t0, dt );
        check( Ld >= Lprev, "L_orbital(t0,dt) monotone" );
        check_angle( Ld, A.L_orbital( t0+dt ), 1e-10, "L_orbital(t0,dt) == L_orbital(t0+dt) mod 2pi" );
        Lprev = Ld;
      }
    }
    // only for elliptic orbits
    Astro H = make_astro( Keplerian{ -2.0, 1.5, 0.3, 0.2, 0.1 }, 0.3 );
    expect_throw( "time_from_L_angle on hyperbola", [&]{ (void)H.time_from_L_angle(0,0.1); } );
  }

  void
  test_gradients() {
    for ( Astro const & A : sample_astro(true,10) ) {
      bool ell = A.e_orbital() < 1;
      std::string tag = fmt::format( "(e={:.3},retro={})", A.e_orbital(), A.retrograde() );
      real_type G[6], GF[6];

      A.theta0_EQ_gradient( G );
      fd_gradient( A, []( Astro const & B ) { return B.theta0_orbital(); }, GF, true );
      check_grad( G, GF, 1e-7, "theta0 gradient "+tag );

      A.M0_EQ_gradient( G );
      fd_gradient( A, []( Astro const & B ) { return B.M0_orbital(); }, GF, ell );
      check_grad( G, GF, 1e-7, "M0 gradient "+tag );

      if ( ell ) {
        real_type E0 = A.E0_EQ_gradient( G );
        check_angle( E0, A.E0_angle(), 1e-14, "E0_EQ_gradient value" );
        fd_gradient( A, []( Astro const & B ) { return B.E0_angle(); }, GF, true );
        check_grad( G, GF, 1e-7, "E0 gradient "+tag );
      } else {
        real_type H0 = A.H0_EQ_gradient( G );
        check_close( H0, A.H0_angle(), 1e-14, "H0_EQ_gradient value" );
        fd_gradient( A, []( Astro const & B ) { return B.H0_angle(); }, GF, false );
        check_grad( G, GF, 1e-7, "H0 gradient "+tag );
      }

      for ( real_type t : sample_times(A,4) ) {
        if ( ell ) {
          real_type E = A.E_EQ_gradient( t, G );
          check_angle( E, A.E_angle(t), 1e-14, "E_EQ_gradient value" );
          fd_gradient( A, [t]( Astro const & B ) { return B.E_angle(t); }, GF, true );
          check_grad( G, GF, 1e-7, "E(t) gradient "+tag );
        } else {
          real_type H = A.H_EQ_gradient( t, G );
          check_close( H, A.H_angle(t), 1e-14, "H_EQ_gradient value" );
          fd_gradient( A, [t]( Astro const & B ) { return B.H_angle(t); }, GF, false );
          check_grad( G, GF, 1e-7, fmt::format("H(t) gradient {} M={:.3}",tag,A.mean_anomaly(t)) );
        }

        real_type L = A.L_orbital_EQ_gradient( t, G );
        check_angle( L, A.L_orbital(t), 1e-14, "L_orbital_EQ_gradient returns L(t)" );
        fd_gradient( A, [t]( Astro const & B ) { return B.L_orbital(t); }, GF, true );
        check_grad( G, GF, 1e-7, "L(t) gradient "+tag );

        A.radius_EQ_gradient( t, G );
        fd_gradient( A, [t]( Astro const & B ) { return B.radius(t); }, GF, false );
        check_grad( G, GF, 1e-7, "radius(t) gradient "+tag );

        A.absolute_velocity_EQ_gradient( t, G );
        fd_gradient( A, [t]( Astro const & B ) { return B.absolute_velocity(t); }, GF, false );
        check_grad( G, GF, 1e-7, "|velocity(t)| gradient "+tag );

        // Jacobians of position and velocity
        real_type JP[3][6], JV[3][6], JPF[3][6], JVF[3][6];
        A.position_EQ_jacobian( t, JP );
        A.velocity_EQ_jacobian( t, JV );
        A.position_EQ_jacobian_FD( t, JPF );
        A.velocity_EQ_jacobian_FD( t, JVF );
        for ( int c = 0; c < 3; ++c ) {
          fd_gradient( A, [t,c]( Astro const & B ) { dvec3_t P; B.position(t,P); return P(c); }, GF, false );
          check_grad( JP[c], GF, 1e-7, fmt::format("position_EQ_jacobian row {} {}",c,tag) );
          check_grad( JPF[c], GF, 1e-5, fmt::format("position_EQ_jacobian_FD row {} {}",c,tag) );
          fd_gradient( A, [t,c]( Astro const & B ) { dvec3_t V; B.velocity(t,V); return V(c); }, GF, false );
          check_grad( JV[c], GF, 1e-7, fmt::format("velocity_EQ_jacobian row {} {}",c,tag) );
          check_grad( JVF[c], GF, 1e-5, fmt::format("velocity_EQ_jacobian_FD row {} {}",c,tag) );
        }
      }

      // Jacobians at fixed L: derivative of P(p,f,g,h,k,L) and V(p,f,g,h,k,L)
      for ( real_type L : { -2.0, 0.3, 1.7, 4.0 } ) {
        if ( !ell && !check_EQ_for_consistency( A.get_EQ(), L ) ) continue;
        real_type JP[3][6], JV[3][6];
        A.position0_EQ_jacobian( JP, L );
        A.velocity0_EQ_jacobian( JV, L );
        Equinoctial const EQ0 = A.get_EQ();
        for ( int c = 0; c < 3; ++c ) {
          real_type GP[6], GV[6];
          for ( int i = 0; i < 6; ++i ) {
            auto fun = [&]( real_type d, bool vel_ ) {
              Equinoctial EQ = EQ0;
              real_type LL = L;
              switch ( i ) {
                case 0: EQ.p += d; break; case 1: EQ.f += d; break; case 2: EQ.g += d; break;
                case 3: EQ.h += d; break; case 4: EQ.k += d; break; default: LL += d; break;
              }
              real_type P[3], V[3];
              equinoctial_to_point_and_velocity( EQ, LL, muS, P, V );
              return vel_ ? V[c] : P[c];
            };
            real_type h = i == 0 ? 1e-4*EQ0.p : 1e-4;
            GP[i] = diff5( [&](real_type d){ return fun(d,false); }, 0.0, h );
            GV[i] = diff5( [&](real_type d){ return fun(d,true);  }, 0.0, h );
          }
          check_grad( JP[c], GP, 1e-8, fmt::format("position0_EQ_jacobian row {} {}",c,tag) );
          check_grad( JV[c], GV, 1e-8, fmt::format("velocity0_EQ_jacobian row {} {}",c,tag) );
        }
      }
    }

    // nearly circular orbit: removable singularity of the L gradient
    for ( real_type e : { 0.0, 1e-12, 1e-9, 1e-6, 1e-3 } ) {
      Astro A;
      A.setup_Equinoctial( "C", 0, 1.2, e*0.6, e*0.8, 0.1, -0.05, false, 0.4, muS );
      real_type G[6], GF[6];
      for ( real_type t : { 30.0, 200.0, 1000.0 } ) {
        A.L_orbital_EQ_gradient( t, G );
        fd_gradient( A, [t]( Astro const & B ) { return B.L_orbital(t); }, GF, true );
        check_grad( G, GF, 2e-7, fmt::format("L(t) gradient near circular e={}",e) );
      }
    }
  }

  // ---------------------------------------------------------------------------

  void
  test_D_SH() {
    Keplerian Ka{ 1.3, 0.2, 0.4, 1.0, 2.0 };
    Astro A = make_astro( Ka, 0.1 );
    check_close( D_SH_similarity(A,A)+1, 1.0, 1e-15, "D_SH(a,a) = 0" );
    for ( real_type d : { 0.01, 0.3, 1.0 } ) {
      // only omega changes: D^2 = (e*2*sin(d/2))^2
      Keplerian Kb = Ka; Kb.omega += d;
      Astro B = make_astro( Kb, 0.1 );
      check_close( D_SH_similarity(A,B), power2(Ka.e*2*std::sin(d/2)), 1e-12, "D_SH omega only" );
      check_close( D_SH_similarity(A,B), D_SH_similarity(B,A), 1e-14, "D_SH symmetric" );
      // only i changes: D^2 = (2 sin(d/2))^2
      Kb = Ka; Kb.i += d;
      B = make_astro( Kb, 0.1 );
      check_close( D_SH_similarity(A,B), power2(2*std::sin(d/2)), 1e-12, "D_SH inclination only" );
      // only Omega changes (Southworth-Hawkins):
      //   (2 sin(I/2))^2 = sin(i)^2 (2 sin(d/2))^2
      //   pi = 2 asin( cos(i) sin(d/2) / cos(I/2) )
      Kb = Ka; Kb.Omega += d;
      B = make_astro( Kb, 0.1 );
      real_type s2I = power2(std::sin(Ka.i)*2*std::sin(d/2));
      real_type piba = 2*std::asin( std::cos(Ka.i)*std::sin(d/2)/std::sqrt(1-s2I/4) );
      check_close( D_SH_similarity(A,B), s2I + power2(Ka.e*2*std::sin(piba/2)), 1e-12, "D_SH node only" );
    }
  }

}

int
main() {
  fmt::print( "test_astro\n" );
  guarded( "setups",                        []{ test_setups(); } );
  guarded( "kinematics vs RK4",             []{ test_kinematics_vs_integration(); } );
  guarded( "time derivatives",              []{ test_time_derivatives(); } );
  guarded( "autodiff",                      []{ test_autodiff(); } );
  guarded( "frames and retrograde",         []{ test_frames_and_retrograde(); } );
  guarded( "local_frame_by_L",              []{ test_local_frame_by_L(); } );
  guarded( "mean motion and its gradient",  []{ test_mean_motion(); } );
  guarded( "time_from_L_angle / revolutions",[]{ test_time_from_L(); } );
  guarded( "gradients and Jacobians",       []{ test_gradients(); } );
  guarded( "D_SH similarity",               []{ test_D_SH(); } );
  return report( "test_astro" );
}

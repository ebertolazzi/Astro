/*--------------------------------------------------------------------------*\
 |  Tests for the free functions of Kepler.hxx / Units.hxx                  |
 |                                                                          |
 |   - unit conversions and constants                                       |
 |   - Kepler equation (elliptic and hyperbolic) and anomaly conversions    |
 |   - Keplerian <-> Equinoctial <-> Cartesian round trips                  |
 |   - invariants (angular momentum, Laplace-Runge-Lenz, energy)            |
 |   - reference frames (equinoctial, Keplerian, RTN) and vector rotations  |
 |   - Gauss variational equations (equinoctial_matrix, odeEQ) checked      |
 |     against the Cartesian dynamics (odeXYZ) through the inverse map      |
\*--------------------------------------------------------------------------*/

#include "astro_test_utils.hh"

using namespace astro_test;
using namespace AstroLib;

namespace {

  // Cartesian state from equinoctial elements, as Eigen vectors
  void
  eq_to_PV( Equinoctial const & EQ, real_type L, real_type mu, dvec3_t & P, dvec3_t & V ) {
    equinoctial_to_point_and_velocity( EQ, L, mu, P.data(), V.data() );
  }

  struct EQstate { Equinoctial EQ; real_type L; Keplerian K; real_type theta, M; };

  EQstate
  PV_to_eq( dvec3_t const & P, dvec3_t const & V, real_type mu ) {
    EQstate S;
    point_and_velocity_to_Equinoctial_and_Keplerian( P, V, mu, S.EQ, S.L, S.K, S.theta, S.M );
    return S;
  }

  // the sample true anomalies valid for a given eccentricity
  std::vector<real_type>
  sample_theta( real_type e, int n = 13 ) {
    std::vector<real_type> th;
    real_type tmax = e < 1 ? pi : 0.97*theta_infinity(e);
    for ( int i = 0; i < n; ++i ) th.push_back( -tmax + (2*tmax*(i+0.5))/n );
    return th;
  }

  void
  test_units() {
    check_close( one_UA_to_km*one_km_to_UA, 1.0, 1e-15, "UA<->km" );
    check_close( one_DAY_to_second*one_second_to_DAY, 1.0, 1e-15, "DAY<->s" );
    // mu_sun in AU^3/day^2 ~ k^2, Gaussian gravitational constant k = 0.01720209895
    check_close( muSun_UA3DAY2, 0.01720209895*0.01720209895, 1e-6, "muSun_UA3DAY2 ~ k^2" );
    check_close( UA_to_km(2.0), 2*one_UA_to_km, 1e-15, "UA_to_km" );
    check_close( UA_by_DAY_to_km_by_s(1.0), one_UA_to_km/86400.0, 1e-15, "UA/day -> km/s" );
    check_close( UA_by_DAY2_to_km_by_s2(1.0), one_UA_to_km/(86400.0*86400.0), 1e-15, "UA/day^2 -> km/s^2" );
    check_close( UA_by_DAY3_to_km_by_s3(1.0), one_UA_to_km/(86400.0*86400.0*86400.0), 1e-15, "UA/day^3 -> km/s^3" );
    // gravity and Newton constants against independent computations
    check_close( oneNewton_to_kg_UA_DAY2, 86400.0*86400.0/(1000.0*1.49597870691E8), 1e-14, "oneNewton_to_kg_UA_DAY2 (independent)" );
    check_close( oneNewton_to_kg_UA_DAY2, 0.04990, 1e-3, "1 m/s^2 ~ 0.0499 UA/day^2" );
    check_close( UA_by_DAY2_to_km_by_s2(oneNewton_to_kg_UA_DAY2), 1e-3, 1e-14, "1 m/s^2 round trip to km/s^2" );
    check_close( gravity_kg_UA_DAY2, 9.80665*86400.0*86400.0/(1000.0*1.49597870691E8), 1e-14, "gravity_kg_UA_DAY2 (independent)" );
    check_close( gravity_kg_UA_DAY2, 9.80665*oneNewton_to_kg_UA_DAY2, 1e-15, "g = 9.80665 m/s^2" );
    check_close( UA_by_DAY2_to_km_by_s2(gravity_kg_UA_DAY2), 9.80665e-3, 1e-14, "g round trip to km/s^2" );
    check_close( gravity_kg_m_s2, 9.80665, 1e-15, "standard gravity" );
    check_close( degrees_to_radiants(180.0), pi, 1e-15, "deg->rad" );
    check_close( radiants_to_degrees(pi/2), 90.0, 1e-15, "rad->deg" );
    check_close( radiants_to_degrees(degrees_to_radiants(37.25)), 37.25, 1e-15, "deg<->rad" );
    // angle reduction
    for ( real_type a : { -25.0, -7.0, -pi, -1.0, 0.0, 1.0, pi, 4.0, 7.0, 100.0 } ) {
      real_type b = a; angle_in_range(b);
      check( b >= 0 && b <= pi2, "angle_in_range range" );
      check_angle( a, b, 1e-12, "angle_in_range same angle" );
      real_type c = a; angle_in_range_symm(c);
      check( c >= -pi && c <= pi, "angle_in_range_symm range" );
      check_angle( a, c, 1e-12, "angle_in_range_symm same angle" );
    }
  }

  void
  test_kepler_equation() {
    // elliptic
    for ( real_type e : { 0.0, 1e-8, 0.01, 0.1, 0.3, 0.5, 0.7, 0.9, 0.97, 0.99, 0.999, 0.99999 } ) {
      for ( real_type M = -20; M <= 20; M += 0.173 ) {
        real_type E = mean_anomaly_to_E( M, e );
        check_angle( E - e*std::sin(E), M, 1e-11, fmt::format("Kepler elliptic e={} M={}", e, M) );
        // inverse chain theta(E) -> M
        real_type th = E_to_true_anomaly( E, e );
        check_angle( true_anomaly_to_mean_anomaly( th, e ), M, 1e-9, fmt::format("theta->M e={} M={}",e,M) );
        check_angle( eccentric_anomaly_to_true_anomaly( E, e ), th, 1e-12, "E->theta generic==elliptic" );
      }
    }
    // hyperbolic
    for ( real_type e : { 1.0001, 1.001, 1.01, 1.1, 1.5, 2.0, 5.0, 20.0 } ) {
      for ( real_type M : { -200.0, -50.0, -10.0, -3.0, -1.0, -0.1, -1e-6, 0.0, 1e-6, 0.1, 0.5, 1.0, 3.0, 10.0, 50.0, 200.0 } ) {
        real_type H = mean_anomaly_to_H( M, e );
        check_close( e*std::sinh(H) - H, M, 1e-12, fmt::format("Kepler hyperbolic e={} M={}", e, M) );
        real_type th = H_to_true_anomaly( H, e );
        check( std::abs(th) < theta_infinity(e), "hyperbolic theta below asymptote" );
        check_close( true_anomaly_to_mean_anomaly( th, e ), M, 1e-8, fmt::format("theta->M hyperbolic e={} M={}",e,M) );
        check_close( eccentric_anomaly_to_true_anomaly( H, e ), th, 1e-12, "H->theta generic==hyperbolic" );
      }
    }
    // hyperbolic: theta beyond the asymptote must be rejected
    expect_throw( "theta beyond asymptote", []{ (void)true_anomaly_to_mean_anomaly( 2.5, 1.5 ); } );
  }

  void
  test_kepler_equinoctial_roundtrip() {
    for ( Keplerian const & K : sample_keplerian(true) ) {
      for ( real_type theta : sample_theta(K.e,7) ) {
        Equinoctial EQ;
        real_type   L;
        from_Keplerian_to_Equinoctial( K, theta, EQ, L );
        check( EQ.retrograde == (std::cos(K.i) < 0), "retrograde flag from inclination" );
        check_close( EQ.p, K.a*(1-K.e*K.e), 1e-14, "p = a(1-e^2)" );
        check_close( std::hypot(EQ.f,EQ.g), K.e, 1e-14, "e = |(f,g)|" );

        Keplerian K2;
        real_type theta2;
        from_equinoctial_to_Keplerian( EQ, L, K2, theta2 );
        check_close( K2.a, K.a, 1e-12, "a round trip" );
        check_close( K2.e, K.e, 1e-12, "e round trip" );
        check_close( K2.i, K.i, 1e-12, "i round trip" );
        check_angle( K2.Omega, K.Omega, 1e-12, "Omega round trip" );
        check_angle( K2.omega, K.omega, 1e-12, "omega round trip" );
        check_angle( theta2, theta, 1e-12, "theta round trip" );

        // invariants functions
        check_close( equinoctial_to_invariant_A(EQ), K.a, 1e-12, "invariant A" );
        check_close( equinoctial_to_invariant_E(EQ), K.e, 1e-12, "invariant E" );
        check_close( equinoctial_to_invariant_I(EQ), K.i, 1e-12, "invariant I" );
        check_angle( equinoctial_to_invariant_uppercase_Omega(EQ), K.Omega, 1e-12, "invariant Omega" );
        check_angle( equinoctial_to_invariant_lowercase_omega(EQ), K.omega, 1e-12, "invariant omega" );

        // the same physical point from Keplerian frame and from EQ
        real_type X[3], Y[3], Z[3];
        Keplerian_to_reference( K, X, Y, Z );
        real_type r = K.a*(1-K.e*K.e)/(1+K.e*std::cos(theta));
        dvec3_t Pk, P, V;
        for ( int j = 0; j < 3; ++j ) Pk(j) = r*(std::cos(theta)*X[j]+std::sin(theta)*Y[j]);
        eq_to_PV( EQ, L, muS, P, V );
        check_vec( P, Pk, 1e-12, "position Keplerian frame == equinoctial" );
        dvec3_t n = P.cross(V).normalized();
        check_vec( n, dvec3_t(Z[0],Z[1],Z[2]), 1e-12, "Keplerian Z = orbit normal" );
      }
    }
  }

  void
  test_equinoctial_cartesian() {
    for ( Keplerian const & K : sample_keplerian(true) ) {
      Equinoctial EQ;
      from_Keplerian_to_Equinoctial( K, EQ );
      for ( real_type theta : sample_theta(K.e) ) {
        real_type L = theta + std::atan2(EQ.g,EQ.f);
        dvec3_t P, V;
        eq_to_PV( EQ, L, muS, P, V );

        // single component functions and separate point/velocity
        real_type P1[3], V1[3];
        equinoctial_to_point( EQ, L, P1 );
        equinoctial_to_velocity( EQ, L, muS, V1 );
        check_vec( P, dvec3_t(P1[0],P1[1],P1[2]), 1e-15, "point == point_and_velocity" );
        check_vec( V, dvec3_t(V1[0],V1[1],V1[2]), 1e-15, "velocity == point_and_velocity" );
        check_close( equinoctial_to_x(EQ,L), P(0), 1e-15, "x" );
        check_close( equinoctial_to_y(EQ,L), P(1), 1e-15, "y" );
        check_close( equinoctial_to_z(EQ,L), P(2), 1e-15, "z" );
        check_close( equinoctial_to_vx(EQ,L,muS), V(0), 1e-15, "vx" );
        check_close( equinoctial_to_vy(EQ,L,muS), V(1), 1e-15, "vy" );
        check_close( equinoctial_to_vz(EQ,L,muS), V(2), 1e-15, "vz" );
        check_close( equinoctial_to_radius(EQ,L), P.norm(), 1e-14, "radius" );
        check_close( equinoctial_to_velocity(EQ,L,muS), V.norm(), 1e-14, "|velocity|" );

        // velocity is the time derivative of the position: dP/dL * dL/dt
        real_type w     = 1+EQ.f*std::cos(L)+EQ.g*std::sin(L);
        real_type L_dot = std::sqrt(muS*EQ.p)*power2(w/EQ.p);
        dvec3_t dPdL = diff5( [&]( real_type LL ) { dvec3_t PP, VV; eq_to_PV(EQ,LL,muS,PP,VV); return PP; }, L, 1e-3 );
        check_vec( dPdL*L_dot, V, 1e-9, "V = dP/dt" );
        // and dV/dt is the Newtonian acceleration
        dvec3_t dVdL = diff5( [&]( real_type LL ) { dvec3_t PP, VV; eq_to_PV(EQ,LL,muS,PP,VV); return VV; }, L, 1e-3 );
        check_vec( dVdL*L_dot, -muS*P/power3(P.norm()), 1e-9, "dV/dt = -mu r/|r|^3" );

        // invariants
        real_type Lv[3], Av[3];
        equinoctial_to_invariant_Lvec( EQ, muS, Lv );
        equinoctial_to_invariant_Avec( EQ, muS, Av );
        dvec3_t Hv = P.cross(V);
        check_vec( dvec3_t(Lv[0],Lv[1],Lv[2]), Hv, 1e-12, "angular momentum r x v" );
        dvec3_t LRL = V.cross(Hv) - muS*P.normalized();
        check_vec( dvec3_t(Av[0],Av[1],Av[2]), LRL, 1e-12, fmt::format("Laplace-Runge-Lenz vector (retro={})",EQ.retrograde) );
        check_close( equinoctial_to_orbit_energy(EQ,muS), V.squaredNorm()/2-muS/P.norm(), 1e-12, "orbit energy" );

        // inverse invariants
        Equinoctial EQ2;
        invariant_to_equinoctial( Lv, Av, muS, EQ.retrograde, EQ2 );
        check_close( EQ2.p, EQ.p, 1e-12, "invariant_to_equinoctial p" );
        check_close( EQ2.f, EQ.f, 1e-12, "invariant_to_equinoctial f" );
        check_close( EQ2.g, EQ.g, 1e-12, "invariant_to_equinoctial g" );
        check_close( EQ2.h, EQ.h, 1e-12, "invariant_to_equinoctial h" );
        check_close( EQ2.k, EQ.k, 1e-12, "invariant_to_equinoctial k" );

        // inverse map
        EQstate S = PV_to_eq( P, V, muS );
        check( S.EQ.retrograde == EQ.retrograde, "retrograde flag preserved" );
        check_close( S.EQ.p, EQ.p, 1e-12, "PV->EQ p" );
        check_close( S.EQ.f, EQ.f, 1e-11, "PV->EQ f" );
        check_close( S.EQ.g, EQ.g, 1e-11, "PV->EQ g" );
        check_close( S.EQ.h, EQ.h, 1e-11, "PV->EQ h" );
        check_close( S.EQ.k, EQ.k, 1e-11, "PV->EQ k" );
        check_angle( S.L, L, 1e-11, "PV->EQ L" );
        check_close( S.K.a, K.a, 1e-10, "PV->K a" );
        check_close( S.K.e, K.e, 1e-11, "PV->K e" );
        check_close( S.K.i, K.i, 1e-11, "PV->K i" );
        check_angle( S.K.Omega, K.Omega, 1e-10, "PV->K Omega" );
        check_angle( S.K.omega, K.omega, 1e-9, "PV->K omega" );
        check_angle( S.theta, theta, 1e-9, "PV->K theta" );
        check_angle( S.M, true_anomaly_to_mean_anomaly(theta,K.e), 1e-9, "PV->K M" );

        // direct Keplerian -> Cartesian
        dvec3_t P2, V2;
        Keplerian_to_point_and_velocity( K, theta, muS, P2, V2 );
        check_vec( P2, P, 1e-12, "Keplerian_to_point_and_velocity P" );
        check_vec( V2, V, 1e-12, "Keplerian_to_point_and_velocity V" );
      }
    }
  }

  void
  test_degenerate_orbits() {
    // circular and/or equatorial orbits: the classical elements are singular
    // but the equinoctial ones are not; the inverse map must be robust
    struct Case { real_type p, f, g, h, k; bool retro; };
    Case cases[] = {
      { 1.0, 0.0,  0.0,  0.0,  0.0, false }, // circular equatorial
      { 1.0, 0.0,  0.0,  0.1, -0.2, false }, // circular inclined
      { 1.3, 0.1, -0.2,  0.0,  0.0, false }, // elliptic equatorial
      { 0.7, 0.0,  0.0,  0.0,  0.0, true  }, // circular equatorial retrograde
      { 2.0, 0.3,  0.1,  0.0,  0.0, true  }, // elliptic equatorial retrograde
      { 1.0, 1e-13, 0.0, 1e-13, 0.0, false }, // almost singular
    };
    for ( Case const & c : cases ) {
      Equinoctial EQ{ c.p, c.f, c.g, c.h, c.k, c.retro };
      for ( real_type L : { -2.0, -0.3, 0.0, 0.7, 2.9, 5.0 } ) {
        dvec3_t P, V;
        eq_to_PV( EQ, L, muS, P, V );
        EQstate S = PV_to_eq( P, V, muS );
        bool finite = std::isfinite(S.EQ.p) && std::isfinite(S.EQ.f) && std::isfinite(S.EQ.g) &&
                      std::isfinite(S.EQ.h) && std::isfinite(S.EQ.k) && std::isfinite(S.L) &&
                      std::isfinite(S.M) && std::isfinite(S.theta);
        check( finite, fmt::format( "degenerate orbit gives finite elements (f={},g={},h={},k={},retro={})", c.f, c.g, c.h, c.k, c.retro ) );
        check_close( S.EQ.p, EQ.p, 1e-12, "degenerate p" );
        check_close( S.EQ.f, EQ.f, 1e-11, "degenerate f" );
        check_close( S.EQ.g, EQ.g, 1e-11, "degenerate g" );
        check_close( S.EQ.h, EQ.h, 1e-11, "degenerate h" );
        check_close( S.EQ.k, EQ.k, 1e-11, "degenerate k" );
        check_angle( S.L, L, 1e-11, "degenerate L" );
        dvec3_t P2, V2;
        eq_to_PV( S.EQ, S.L, muS, P2, V2 );
        check_vec( P2, P, 1e-12, "degenerate re-evaluated P" );
        check_vec( V2, V, 1e-12, "degenerate re-evaluated V" );
      }
    }
  }

  void
  test_anomaly_conversions() {
    for ( real_type e : { 0.0, 0.1, 0.5, 0.9, 0.995, 1.2, 2.0, 7.0 } ) {
      for ( real_type theta : sample_theta(e,17) ) {
        real_type M = true_anomaly_to_mean_anomaly( theta, e );
        check_angle( mean_anomaly_to_true_anomaly( M, e ), theta, 1e-9, fmt::format("M->theta e={}",e) );
        if ( e < 1 ) {
          real_type E = true_anomaly_to_eccentric_anomaly( theta, e );
          check_angle( E_to_true_anomaly(E,e), theta, 1e-12, "theta->E->theta" );
          check_angle( eccentric_anomaly_to_mean_anomaly(E,e), M, 1e-12, "E->M" );
        } else {
          real_type H = true_anomaly_to_H( theta, e );
          check_close( H_to_true_anomaly(H,e), theta, 1e-12, "theta->H->theta" );
          check_close( H_to_mean_anomaly(H,e), M, 1e-12, "H->M" );
        }
      }
    }
    // mean longitude <-> true longitude
    for ( Keplerian const & K : sample_keplerian(true,10) ) {
      Equinoctial EQ;
      from_Keplerian_to_Equinoctial( K, EQ );
      for ( real_type theta : sample_theta(K.e,9) ) {
        real_type L      = theta + std::atan2(EQ.g,EQ.f);
        real_type lambda = true_longitude_to_mean_longitude( EQ, L );
        check_angle( lambda - std::atan2(EQ.g,EQ.f), true_anomaly_to_mean_anomaly(theta,K.e), 1e-10, "mean longitude definition" );
        check_angle( mean_longitude_to_true_longitude( EQ, lambda ), L, 1e-9, "mean <-> true longitude" );
      }
    }
  }

  void
  test_frames() {
    for ( Keplerian const & K : sample_keplerian(true,20) ) {
      Equinoctial EQ;
      from_Keplerian_to_Equinoctial( K, EQ );

      // equinoctial reference frame: P(L) = r (cos L f + sin L g), w = normal
      real_type f[3], g[3], w[3];
      equinoctial_to_reference( EQ, f, g, w );
      dvec3_t F(f[0],f[1],f[2]), G(g[0],g[1],g[2]), W(w[0],w[1],w[2]);
      check_close( F.norm(), 1.0, 1e-14, "|f|=1" );
      check_close( G.norm(), 1.0, 1e-14, "|g|=1" );
      check_close( F.dot(G)+1, 1.0, 1e-14, "f.g=0" );
      check_vec( F.cross(G), W, 1e-14, "f x g = w" );

      for ( real_type theta : sample_theta(K.e,7) ) {
        real_type L = theta + std::atan2(EQ.g,EQ.f);
        dvec3_t P, V;
        eq_to_PV( EQ, L, muS, P, V );
        check_vec( P.normalized(), std::cos(L)*F+std::sin(L)*G, 1e-12, fmt::format("P direction = cosL f + sinL g (retro={})",EQ.retrograde) );
        check_vec( P.cross(V).normalized(), W, 1e-12, "w = orbit normal" );

        // RTN frames
        dvec3_t Dr, Dt, Dn, Er, Et, En;
        point_and_velocity_to_Frenet_RTN( P, V, Dr, Dt, Dn );
        equinoctial_to_Frenet_RTN( EQ, L, Er, Et, En );
        check_vec( Dr, Er, 1e-12, "RTN r" );
        check_vec( Dt, Et, 1e-12, "RTN t" );
        check_vec( Dn, En, 1e-12, "RTN n" );
        check_vec( Er.cross(Et), En, 1e-13, "RTN right handed" );
        check( Et.dot(V) > 0, "RTN t along motion" );

        Eigen::Matrix<real_type,3,3> R = equinoctial_to_RTN_matrix( EQ, L );
        check_close( (R*R.transpose()-Eigen::Matrix<real_type,3,3>::Identity()).norm()+1, 1.0, 1e-14, "RTN matrix orthogonal" );
        check_vec( R.row(0).transpose(), Er, 1e-15, "RTN matrix row 0" );
        check_vec( R.row(2).transpose(), En, 1e-15, "RTN matrix row 2" );

        // vector transformations RTN <-> XYZ, and the two variants agree
        Rand Rnd( 99 );
        dvec3_t T = Rnd.vec(-1,1), Txyz, Txyz2, Trtn, Trtn2;
        equinoctial_Trtn_to_Txyz( EQ, L, T, Txyz );
        point_and_velocity_Trtn_to_Txyz( P, V, T, Txyz2 );
        check_vec( Txyz, Txyz2, 1e-12, "Trtn->Txyz EQ vs PV" );
        equinoctial_Txyz_to_Trtn( EQ, L, Txyz, Trtn );
        point_and_velocity_Txyz_to_Trtn( P, V, Txyz, Trtn2 );
        check_vec( Trtn, T, 1e-12, "Txyz->Trtn inverse (EQ)" );
        check_vec( Trtn2, T, 1e-12, "Txyz->Trtn inverse (PV)" );
        check_close( Txyz.norm(), T.norm(), 1e-14, "rotation preserves norm" );
      }
    }
  }

  void
  test_gauss_equations() {
    // The Gauss variational equations must coincide with the derivative of the
    // inverse map PV->EQ along the perturbed Cartesian flow.
    //   d EQ / dt = J(P,V) * [ V ; -mu P/r^3 + a ]
    // with a = Trtn rotated in XYZ.
    for ( Keplerian const & K : sample_keplerian(false,10) ) {
      Equinoctial EQ;
      from_Keplerian_to_Equinoctial( K, EQ );
      for ( real_type theta : sample_theta(K.e,5) ) {
        real_type L = theta + std::atan2(EQ.g,EQ.f);
        dvec3_t P, V;
        eq_to_PV( EQ, L, muS, P, V );

        Rand Rnd( 1234 );
        dvec3_t Trtn = Rnd.vec(-1e-3,1e-3), Txyz;
        equinoctial_Trtn_to_Txyz( EQ, L, Trtn, Txyz );

        // flow of the perturbed Cartesian problem
        real_type mass = 1.7;
        auto state_at = [&]( real_type dt ) -> EQstate {
          // second order Taylor expansion of the Cartesian motion is enough
          // because the stencil evaluates only the first derivative
          dvec3_t acc = -muS*P/power3(P.norm()) + Txyz/mass;
          dvec3_t PP  = P + dt*V + (dt*dt/2)*acc;
          dvec3_t VV  = V + dt*acc;
          return PV_to_eq( PP, VV, muS );
        };
        real_type h = 1e-3;
        EQstate Sp1 = state_at(h), Sm1 = state_at(-h);
        EQstate Sp2 = state_at(2*h), Sm2 = state_at(-2*h);
        auto d5 = [h]( real_type fm2, real_type fm1, real_type fp1, real_type fp2 ) {
          return ( (fm2-fp2) + 8*(fp1-fm1) ) / (12*h);
        };
        real_type dEQ[6] = {
          d5( Sm2.EQ.p, Sm1.EQ.p, Sp1.EQ.p, Sp2.EQ.p ),
          d5( Sm2.EQ.f, Sm1.EQ.f, Sp1.EQ.f, Sp2.EQ.f ),
          d5( Sm2.EQ.g, Sm1.EQ.g, Sp1.EQ.g, Sp2.EQ.g ),
          d5( Sm2.EQ.h, Sm1.EQ.h, Sp1.EQ.h, Sp2.EQ.h ),
          d5( Sm2.EQ.k, Sm1.EQ.k, Sp1.EQ.k, Sp2.EQ.k ),
          // L can jump by 2pi: unwrap with respect to the central value
          d5( L+angle_diff(Sm2.L,L), L+angle_diff(Sm1.L,L), L+angle_diff(Sp1.L,L), L+angle_diff(Sp2.L,L) )
        };

        real_type A[6][3];
        real_type b = equinoctial_matrix( EQ, L, muS, A );
        real_type rhs[6];
        for ( int i = 0; i < 6; ++i )
          rhs[i] = ( A[i][0]*Trtn(0) + A[i][1]*Trtn(1) + A[i][2]*Trtn(2) ) / mass;
        rhs[5] += b;

        real_type Z[6] = { EQ.p, EQ.f, EQ.g, EQ.h, EQ.k, L }, res[6];
        odeEQ( Trtn(0), Trtn(1), Trtn(2), mass, muS, Z, res, EQ.retrograde );

        char const * nm[] = { "p", "f", "g", "h", "k", "L" };
        for ( int i = 0; i < 6; ++i ) {
          real_type scale = std::abs(b) + 1e-3/mass; // natural size of the rates
          check( std::abs(rhs[i]-dEQ[i]) <= 1e-6*scale,
                 fmt::format( "Gauss equation d{}/dt (retro={}): matrix {:.10g} vs FD {:.10g}", nm[i], EQ.retrograde, rhs[i], dEQ[i] ) );
          check( std::abs(res[i]-rhs[i]) <= 1e-12*scale, fmt::format( "odeEQ == equinoctial_matrix ({})", nm[i] ) );
        }

        // odeXYZ is the Cartesian dynamics
        real_type ZX[6] = { P(0), P(1), P(2), V(0), V(1), V(2) }, resX[6];
        odeXYZ( Trtn(0), Trtn(1), Trtn(2), mass, muS, ZX, resX );
        dvec3_t acc = -muS*P/power3(P.norm()) + Txyz/mass;
        check_vec( dvec3_t(resX[0],resX[1],resX[2]), V, 1e-15, "odeXYZ dP/dt" );
        check_vec( dvec3_t(resX[3],resX[4],resX[5]), acc, 1e-13, "odeXYZ dV/dt" );
      }
    }
  }

  void
  test_apsides() {
    for ( Keplerian const & K : sample_keplerian(false,10) ) {
      Equinoctial EQ;
      from_Keplerian_to_Equinoctial( K, EQ );
      check_close( equinoctial_to_periapsis(EQ), K.a*(1-K.e), 1e-12, "periapsis" );
      check_close( equinoctial_to_apoapsis(EQ),  K.a*(1+K.e), 1e-12, "apoapsis" );
      real_type rmin = 1e100, rmax = 0;
      for ( int i = 0; i < 4000; ++i ) {
        real_type r = equinoctial_to_radius( EQ, i*pi2/4000 );
        rmin = std::min(rmin,r); rmax = std::max(rmax,r);
      }
      check_close( rmin, K.a*(1-K.e), 1e-5, "sampled periapsis" );
      check_close( rmax, K.a*(1+K.e), 1e-5, "sampled apoapsis" );
    }
  }

}

int
main() {
  fmt::print( "test_kepler\n" );
  guarded( "units and angles",                []{ test_units(); } );
  guarded( "Kepler equation",                 []{ test_kepler_equation(); } );
  guarded( "Keplerian <-> Equinoctial",       []{ test_kepler_equinoctial_roundtrip(); } );
  guarded( "Equinoctial <-> Cartesian",       []{ test_equinoctial_cartesian(); } );
  guarded( "degenerate (circular/equatorial)",[]{ test_degenerate_orbits(); } );
  guarded( "anomaly conversions",             []{ test_anomaly_conversions(); } );
  guarded( "reference frames",                []{ test_frames(); } );
  guarded( "Gauss variational equations",     []{ test_gauss_equations(); } );
  guarded( "apsides",                         []{ test_apsides(); } );
  return report( "test_kepler" );
}

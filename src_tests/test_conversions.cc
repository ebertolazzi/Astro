/*--------------------------------------------------------------------------*\
 |  Tests of anomalies, element conversions and orbit invariants            |
 |                                                                          |
 |   - anomalies: known values, closed forms, hyperbolic anomaly, round     |
 |     trips on a grid                                                      |
 |   - Keplerian / Equinoctial / Quaternionic <-> Cartesian on a grid with  |
 |     circular and equatorial (singular) orbits, invariants of the         |
 |     Keplerian elements                                                   |
 |   - circular equatorial orbit, circular orbit type (is_singular)         |
 |   - RTN frame = perifocal frame rotated by the true anomaly              |
 |   - invariants of an Astro object (energy, period, angular momentum)     |
 |                                                                          |
 |  Rewritten for the current API from the tests Anomaly, Conversions and   |
 |  Orbit of Astro (https://github.com/StoccoDavide/Astro), Copyright (c)   |
 |  2025 Davide Stocco and Enrico Bertolazzi, BSD 2-Clause License.         |
 |  Original tests by Davide Stocco.                                        |
\*--------------------------------------------------------------------------*/

#include "astro_test_utils.hh"

using namespace astro_test;
using namespace AstroLib;

namespace {

  constexpr real_type MU = 1.0;

  real_type
  rel_state_diff( dvec3_t const & P, dvec3_t const & V, dvec3_t const & P0, dvec3_t const & V0 ) {
    return std::max( (P-P0).norm()/P0.norm(), (V-V0).norm()/V0.norm() );
  }

  // ---------------------------------------------------------------------------
  void
  test_anomaly_known_values() {
    // circular orbits: all the anomalies coincide
    for ( real_type nu : { 0.0, 1.0, 3.0, 5.5 } ) {
      check_angle( true_anomaly_to_eccentric_anomaly( nu, 0.0 ), nu, 1e-15, "circular nu->E" );
      check_angle( true_anomaly_to_mean_anomaly( nu, 0.0 ),      nu, 1e-15, "circular nu->M" );
      check_angle( E_to_true_anomaly( nu, 0.0 ),                 nu, 1e-15, "circular E->nu" );
      check_angle( mean_anomaly_to_E( nu, 0.0 ),                 nu, 1e-15, "circular M->E" );
      check_angle( mean_anomaly_to_true_anomaly( nu, 0.0 ),      nu, 1e-15, "circular M->nu" );
    }
    // periapsis and apoapsis are fixed points
    for ( real_type e : { 0.1, 0.5, 0.9 } ) {
      check_angle( true_anomaly_to_mean_anomaly( 0.0, e ), 0.0, 1e-15, "periapsis nu=0 -> M=0" );
      check_angle( true_anomaly_to_mean_anomaly( pi,  e ), pi,  1e-15, "apoapsis nu=pi -> M=pi" );
      check_angle( mean_anomaly_to_E( 0.0, e ), 0.0, 1e-15, "M=0 -> E=0" );
      check_angle( mean_anomaly_to_E( pi,  e ), pi,  1e-15, "M=pi -> E=pi" );
    }
    // closed form tan(E/2) = sqrt((1-e)/(1+e)) tan(nu/2)
    real_type e = 0.3, nu = 1.2;
    check_close( true_anomaly_to_eccentric_anomaly( nu, e ),
                 2*std::atan( std::sqrt((1-e)/(1+e))*std::tan(nu/2) ), 1e-15, "tan(E/2) closed form" );
    // Kepler's equation
    real_type E = mean_anomaly_to_E( 2.0, 0.7 );
    check_close( E - 0.7*std::sin(E), 2.0, 1e-14, "Kepler equation" );
    // M = E - e sin E
    check_close( eccentric_anomaly_to_mean_anomaly( 1.1, 0.4 ), 1.1-0.4*std::sin(1.1), 1e-15, "E->M" );
    // anomaly of a circular orbit by mean motion: nu = M + 2 e sin M + ... (small e)
    real_type ee = 1e-6, M = 1.3;
    check_close( mean_anomaly_to_true_anomaly( M, ee ), M + 2*ee*std::sin(M), 1e-11, "small eccentricity expansion" );
  }

  void
  test_hyperbolic_anomaly() {
    for ( real_type e : { 1.1, 2.0, 5.0 } ) {
      for ( real_type M : { -20.0, -1.0, 0.3, 4.0, 50.0 } ) {
        real_type H = mean_anomaly_to_H( M, e );
        check_close( H_to_mean_anomaly( H, e ), M, 1e-10*std::max(1.0,std::abs(M)), "H->M->H" );
        check_close( e*std::sinh(H) - H, M, 1e-12, "hyperbolic Kepler equation" );
        // closed form tan(nu/2) = sqrt((e+1)/(e-1)) tanh(H/2)
        real_type nuH = H_to_true_anomaly( H, e );
        check_close( nuH, 2*std::atan( std::sqrt((e+1)/(e-1))*std::tanh(H/2) ), 1e-13, "tan(nu/2) closed form (hyperbolic)" );
        // odd symmetry
        check_close( mean_anomaly_to_H( -M, e ), -H, 1e-11, "H odd in M" );
        check( std::abs(nuH) < theta_infinity(e), "below the asymptote" );
      }
      check_close( H_to_true_anomaly( 0.0, e ), 0.0, 1e-15, "H=0 -> nu=0" );
      check_close( true_anomaly_to_H( 0.0, e ), 0.0, 1e-15, "nu=0 -> H=0" );
      check_close( H_to_mean_anomaly( 0.0, e ), 0.0, 1e-15, "H=0 -> M=0" );
    }
  }

  //! nu -> E -> M -> E -> nu (revolutions included) on a grid
  void
  test_anomaly_roundtrip_grid() {
    for ( real_type e : { 0.0, 0.01, 0.2, 0.6, 0.9 } ) {
      for ( real_type nu : { 0.0, 0.1, 1.5, pi, 4.0, pi2-1e-3 } ) {
        for ( int rev : { 0, 1, -2 } ) {
          real_type th = nu + rev*pi2;
          real_type E  = true_anomaly_to_eccentric_anomaly( th, e );
          real_type M  = eccentric_anomaly_to_mean_anomaly( E, e );
          check_angle( E_to_true_anomaly( E, e ), th, 1e-12, "E -> nu" );
          check_angle( mean_anomaly_to_E( M, e ), E, 1e-12, "M -> E" );
          check_angle( mean_anomaly_to_true_anomaly( M, e ), th, 1e-12, "M -> nu" );
          check_angle( true_anomaly_to_mean_anomaly( th, e ), M, 1e-12, "nu -> M" );
          // the revolutions are kept by the continuous conversion nu -> E
          check( std::abs( (E - nu) - rev*pi2 ) < 0.7*pi2 + 1.0, "revolutions kept by nu -> E" );
        }
      }
    }
  }

  // ---------------------------------------------------------------------------
  // conversions on a grid
  // ---------------------------------------------------------------------------
  void
  test_conversion_grid() {
    long n = 0;
    for ( real_type a : { 0.7, 1.0, 3.0 } )
    for ( real_type e : { 0.0, 1e-4, 0.3, 0.8 } )
    for ( real_type i : { 0.0, 1e-6, 0.5, pi/2, 2.5, pi } )
    for ( real_type Om : { 0.0, 1.0, 4.0 } )
    for ( real_type om : { 0.0, 2.0, 5.0 } )
    for ( real_type nu : { 0.0, 0.7, 3.0, 6.0 } ) {
      ++n;
      Keplerian K{ a, e, i, Om, om };
      dvec3_t P, V;
      Keplerian_to_point_and_velocity( K, nu, MU, P, V );

      // Cartesian -> Equinoctial + Keplerian -> Cartesian
      Equinoctial EQ; Keplerian K2; real_type L, th, M0;
      point_and_velocity_to_Equinoctial_and_Keplerian( P, V, MU, EQ, L, K2, th, M0 );
      real_type Pa[3], Va[3];
      equinoctial_to_point_and_velocity( EQ, L, MU, Pa, Va );
      real_type d = rel_state_diff( dvec3_t(Pa[0],Pa[1],Pa[2]), dvec3_t(Va[0],Va[1],Va[2]), P, V );
      check( d < 1e-12, fmt::format( "Equinoctial round trip: {:.3g}", d ) );
      check( EQ.sanity_check(), "Equinoctial from Cartesian is valid" );

      // invariants of the Keplerian elements (acos-like conditioning near i = 0, pi)
      check( std::abs(K2.a-a) < 1e-12*a, fmt::format( "a invariant: {:.3g}", K2.a-a ) );
      check( std::abs(K2.e-e) < 1e-12,   fmt::format( "e invariant: {:.3g}", K2.e-e ) );
      check( std::abs(K2.i-i) < 1e-7,    fmt::format( "i invariant: {:.3g}", K2.i-i ) );

      // Keplerian elements back to the Cartesian state
      dvec3_t P3, V3;
      Keplerian_to_point_and_velocity( K2, th, MU, P3, V3 );
      d = rel_state_diff( P3, V3, P, V );
      check( d < 1e-12, fmt::format( "Keplerian round trip: {:.3g}", d ) );

      // Quaternionic
      Quaternionic Q;
      point_and_velocity_to_quaternionic( P, V, MU, Q );
      check( Q.sanity_check( 1e-14 ), "Quaternionic is valid" );
      check( std::abs( std::hypot(Q.f,Q.g) - e ) < 1e-12, "|(f,g)| = e" );
      quaternionic_to_point_and_velocity( Q, MU, P3, V3 );
      d = rel_state_diff( P3, V3, P, V );
      check( d < 1e-12, fmt::format( "Quaternionic round trip: {:.3g}", d ) );
    }
    check( n == 3*4*6*3*3*4, "grid size" );
  }

  void
  test_circular_equatorial() {
    dvec3_t P, V;
    Keplerian_to_point_and_velocity( Keplerian{ 2.0, 0.0, 0.0, 0.0, 0.0 }, 0.0, MU, P, V );
    check( (P-dvec3_t(2,0,0)).norm() < 1e-15, "circular equatorial: P" );
    check( (V-dvec3_t(0,std::sqrt(0.5),0)).norm() < 1e-15, "circular equatorial: V" );
    // retrograde
    Keplerian_to_point_and_velocity( Keplerian{ 2.0, 0.0, pi, 0.0, 0.0 }, 0.0, MU, P, V );
    check( (P-dvec3_t(2,0,0)).norm() < 1e-15, "circular equatorial retrograde: P" );
    check( (V-dvec3_t(0,-std::sqrt(0.5),0)).norm() < 1e-14, "circular equatorial retrograde: V" );
    // the elements recovered from the state follow the convention Omega = omega = 0
    Equinoctial EQ; Keplerian K; real_type L, th, M0;
    point_and_velocity_to_Equinoctial_and_Keplerian( dvec3_t(2,0,0), dvec3_t(0,std::sqrt(0.5),0), MU, EQ, L, K, th, M0 );
    check( std::abs(K.a-2.0) < 1e-14 && K.e < 1e-14 && K.i < 1e-14, "circular equatorial elements" );
    check( std::abs(EQ.f) < 1e-14 && std::abs(EQ.g) < 1e-14 && std::abs(EQ.h) < 1e-14 && std::abs(EQ.k) < 1e-14, "f=g=h=k=0" );
    check( K.is_singular() && !EQ.is_singular(), "Keplerian singular, equinoctial regular" );
  }

  void
  test_circular_orbit_type() {
    dvec3_t P(1,0,0), V(0,1,0);
    Equinoctial EQ; Keplerian K; real_type L, th, M0;
    point_and_velocity_to_Equinoctial_and_Keplerian( P, V, MU, EQ, L, K, th, M0 );
    check( std::abs(K.e) < 1e-15, "circular: e = 0" );
    check( K.is_singular(), "circular orbit: Keplerian is singular" );
    check( K.sanity_check(), "circular orbit: Keplerian is valid" );
    check( eccentricity_vector( P, V, MU ).norm() < 1e-15, "circular: eccentricity vector = 0" );
    // slightly eccentric: nonsingular with the default tolerance if inclined
    Keplerian_to_point_and_velocity( Keplerian{1.0,0.1,0.6,0.2,0.3}, 0.5, MU, P, V );
    point_and_velocity_to_Equinoctial_and_Keplerian( P, V, MU, EQ, L, K, th, M0 );
    check( K.is_nonsingular(), "e=0.1, i=0.6: nonsingular" );
  }

  // ---------------------------------------------------------------------------
  // frames
  // ---------------------------------------------------------------------------
  void
  test_rtn_perifocal() {
    // RTN frame = perifocal frame (Keplerian_to_reference) rotated by the true anomaly:
    //   r = cos(nu) X + sin(nu) Y,  t = -sin(nu) X + cos(nu) Y,  n = Z
    for ( Keplerian const & K : sample_keplerian(true,10) ) {
      real_type X[3], Y[3], Z[3];
      Keplerian_to_reference( K, X, Y, Z );
      dvec3_t Xv(X[0],X[1],X[2]), Yv(Y[0],Y[1],Y[2]), Zv(Z[0],Z[1],Z[2]);
      real_type tmax = K.e < 1 ? pi : theta_infinity(K.e);
      for ( real_type f : { -0.9, -0.3, 0.0, 0.4, 0.8 } ) {
        real_type nu = f*tmax;
        dvec3_t P, V;
        Keplerian_to_point_and_velocity( K, nu, MU, P, V );
        dvec3_t Dr, Dt, Dn;
        point_and_velocity_to_Frenet_RTN( P, V, Dr, Dt, Dn );
        check_vec( Dr,  std::cos(nu)*Xv + std::sin(nu)*Yv, 1e-12, "r = cos(nu) X + sin(nu) Y" );
        check_vec( Dt, -std::sin(nu)*Xv + std::cos(nu)*Yv, 1e-12, "t = -sin(nu) X + cos(nu) Y" );
        check_vec( Dn, Zv, 1e-12, "n = Z" );
      }
    }
  }

  // ---------------------------------------------------------------------------
  // invariants of an Astro object
  // ---------------------------------------------------------------------------
  void
  test_orbit_invariants() {
    for ( Keplerian K : { Keplerian{ 1.4, 0.2, 0.4, 0.5, 1.3 }, Keplerian{ 1.4, 0.2, 2.6, 0.5, 1.3 } } ) {
      Astro A("orbit");
      A.setup_Keplerian( "orbit", 0.0, K.a, K.e, K.Omega, K.omega, K.i, 2.0, MU );
      dvec3_t P, V;
      A.position( 0.0, P );
      A.velocity( 0.0, V );
      real_type r = P.norm();
      check_close( A.orbit_energy(), V.squaredNorm()/2 - MU/r, 1e-13, "energy = v^2/2 - mu/r" );
      check_close( A.orbit_energy(), -MU/(2*K.a), 1e-13, "energy = -mu/(2a)" );
      check_close( A.period(), pi2*std::sqrt(power3(K.a)/MU), 1e-13, "period" );

      real_type Lv[3], Av[3];
      equinoctial_to_invariant_Lvec( A.get_EQ(), MU, Lv );
      equinoctial_to_invariant_Avec( A.get_EQ(), MU, Av );
      dvec3_t H = P.cross(V);
      check_vec( dvec3_t(Lv[0],Lv[1],Lv[2]), H, 1e-13, "L = r x v" );
      check_vec( dvec3_t(Av[0],Av[1],Av[2]), V.cross(H) - MU*P/r, 1e-13, "A = v x L - mu r/|r|" );
      check_close( H.norm(), std::sqrt(MU*K.a*(1-K.e*K.e)), 1e-13, "|L| = sqrt(mu p)" );
      check_close( dvec3_t(Av[0],Av[1],Av[2]).norm(), MU*K.e, 1e-13, "|A| = mu e" );
      check_vec( eccentricity_vector( P, V, MU ), dvec3_t(Av[0],Av[1],Av[2])/MU, 1e-13, "e = A/mu" );
      // normal and ellipse frame
      real_type N[3];
      A.normal( N );
      check_vec( dvec3_t(N[0],N[1],N[2]), H.normalized(), 1e-13, "normal" );
    }
  }

}

int
main() {
  fmt::print( "test_conversions\n" );
  guarded( "anomalies: known values",           []{ test_anomaly_known_values(); } );
  guarded( "hyperbolic anomaly",                []{ test_hyperbolic_anomaly(); } );
  guarded( "anomaly round trips on a grid",     []{ test_anomaly_roundtrip_grid(); } );
  guarded( "conversions on a grid",             []{ test_conversion_grid(); } );
  guarded( "circular equatorial orbit",         []{ test_circular_equatorial(); } );
  guarded( "circular orbit type",               []{ test_circular_orbit_type(); } );
  guarded( "RTN = perifocal rotated by nu",     []{ test_rtn_perifocal(); } );
  guarded( "orbit invariants",                  []{ test_orbit_invariants(); } );
  return report( "test_conversions" );
}

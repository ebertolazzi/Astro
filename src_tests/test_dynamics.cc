/*--------------------------------------------------------------------------*\
 |  Tests for Dynamics.hxx: quaternionic elements and Gauss equations       |
 |                                                                          |
 |   - Cartesian <-> Quaternionic round trip (incl. i=0, i=pi, e=0, e~1)    |
 |   - consistency with the Equinoctial / Keplerian conversions             |
 |   - zero acceleration: only the fast angle moves                         |
 |   - Keplerian / Equinoctial / Quaternionic rates mapped to Cartesian by  |
 |     central differences of the conversion, compared with cartesian_eom   |
 |   - q.dq/dt = 0 and a short integration against the Cartesian flow       |
\*--------------------------------------------------------------------------*/

#include "astro_test_utils.hh"

using namespace astro_test;
using namespace AstroLib;

namespace {

  struct Orbit { dvec3_t P, V; };

  Orbit
  orbit_from_K( Keplerian const & K, real_type theta ) {
    Orbit O;
    Keplerian_to_point_and_velocity( K, theta, muS, O.P, O.V );
    return O;
  }

  // orbits, including the degenerate ones
  std::vector<Orbit>
  sample_orbits( bool degenerate ) {
    std::vector<Orbit> v;
    for ( Keplerian const & K : sample_keplerian(false,12) )
      for ( real_type th : { -2.9, -1.0, 0.0, 0.7, 2.0, 3.1 } )
        v.push_back( orbit_from_K( K, th ) );
    if ( degenerate ) {
      //                  a    e     i              Omega omega
      for ( Keplerian K : {
        Keplerian{ 1.0, 0.2,  0.0,          0.0, 0.5  }, // equatorial prograde
        Keplerian{ 1.0, 0.2,  pi,           0.0, 0.5  }, // equatorial retrograde
        Keplerian{ 1.0, 0.2,  pi-1e-9,      0.3, 0.5  }, // almost equatorial retrograde
        Keplerian{ 1.0, 0.2,  pi-1e-12,     1.3, 0.5  },
        Keplerian{ 1.0, 0.2,  1e-9,         0.3, 0.5  },
        Keplerian{ 1.2, 0.0,  0.7,          0.4, 0.0  }, // circular
        Keplerian{ 1.2, 0.0,  2.7,          0.4, 0.0  }, // circular retrograde
        Keplerian{ 1.2, 0.0,  0.0,          0.0, 0.0  }, // circular equatorial
        Keplerian{ 1.2, 0.0,  pi,           0.0, 0.0  },
        Keplerian{ 2.0, 0.98, 0.5,          1.0, 2.0  }, // high eccentricity
        Keplerian{ 2.0, 0.98, 2.9,          1.0, 2.0  },
        Keplerian{ 2.0, 0.99, pi/2,         1.0, 2.0  }, // polar
      } ) {
        for ( real_type th : { -3.0, -1.0, 0.0, 0.8, 2.5 } ) v.push_back( orbit_from_K( K, th ) );
      }
    }
    return v;
  }

  real_type
  rel_diff( dvec3_t const & a, dvec3_t const & b ) {
    real_type s = std::max( a.norm(), b.norm() );
    return s > 0 ? (a-b).norm()/s : 0;
  }

  void
  test_roundtrip() {
    for ( Orbit const & O : sample_orbits(true) ) {
      Quaternionic Q;
      point_and_velocity_to_quaternionic( O.P, O.V, muS, Q );
      real_type nq = std::sqrt( Q.q0*Q.q0+Q.q1*Q.q1+Q.q2*Q.q2+Q.q3*Q.q3 );
      check_close( nq, 1.0, 1e-15, "|q| = 1" );
      check( Q.q0 >= 0, "q0 >= 0" );
      check( Q.theta >= 0 && Q.theta <= pi2, "theta in [0,2pi]" );

      dvec3_t P, V;
      quaternionic_to_point_and_velocity( Q, muS, P, V );
      check( rel_diff(P,O.P) < 1e-12, fmt::format( "round trip P: {:.3g}", rel_diff(P,O.P) ) );
      check( rel_diff(V,O.V) < 1e-12, fmt::format( "round trip V: {:.3g}", rel_diff(V,O.V) ) );

      // p, orbit normal and eccentricity
      dvec3_t   h = O.P.cross(O.V);
      check_close( Q.p, h.squaredNorm()/muS, 1e-14, "p = h^2/mu" );
      dvec4_t q; q << Q.q0, Q.q1, Q.q2, Q.q3;
      dmat3_t R = quaternion_to_rotation( q );
      check( rel_diff( dvec3_t(R.col(2)), dvec3_t(h/h.norm()) ) < 1e-13, "ideal frame z-axis = orbit normal" );
      dvec3_t e = O.V.cross(h)/muS - O.P/O.P.norm();
      check_close( std::hypot(Q.f,Q.g), e.norm(), 1e-12, "e = |(f,g)|" );
    }
  }

  void
  test_rotation_quaternion() {
    Rand Rnd( 99 );
    for ( int i = 0; i < 200; ++i ) {
      dvec4_t q;
      q << Rnd(-1,1), Rnd(-1,1), Rnd(-1,1), Rnd(-1,1);
      dmat3_t R = quaternion_to_rotation( q );
      check( (R*R.transpose()-dmat3_t::Identity()).norm() < 1e-14, "R orthogonal (also if |q|!=1)" );
      check_close( R.determinant(), 1.0, 1e-14, "det R = 1" );
      dvec4_t u = rotation_to_quaternion( R );
      q.normalize();
      if ( q.coeff(0) < 0 ) q = -q;
      check( (u-q).norm() < 1e-13, "rotation_to_quaternion inverse" );
    }
    // rotation of pi/2 about z: x -> y
    dvec4_t q; q << std::cos(pi/4), 0, 0, std::sin(pi/4);
    dmat3_t R = quaternion_to_rotation( q );
    check( (R*dvec3_t(1,0,0)-dvec3_t(0,1,0)).norm() < 1e-15, "Rz(pi/2) x = y" );
  }

  void
  test_equinoctial_consistency() {
    for ( Orbit const & O : sample_orbits(true) ) {
      Equinoctial  EQ;
      Keplerian    K;
      real_type    L, theta, M0;
      point_and_velocity_to_Equinoctial_and_Keplerian( O.P, O.V, muS, EQ, L, K, theta, M0 );
      Quaternionic Q;
      point_and_velocity_to_quaternionic( O.P, O.V, muS, Q );

      // quaternionic (from Cartesian) -> equinoctial: same elements
      Equinoctial EQ2;
      real_type   L2;
      quaternionic_to_equinoctial( Q, EQ2, L2 );
      // exactly polar orbits (w_z ~ 1e-17 of either sign): both the prograde and
      // the retrograde representations are valid, so the flag may differ
      bool polar = std::abs( O.P.cross(O.V).normalized().z() ) < 1e-10;
      if ( !polar ) {
        check( EQ2.retrograde == EQ.retrograde, "retrograde flag" );
        check_close( EQ2.p, EQ.p, 1e-13, "p" );
        check_close( EQ2.f, EQ.f, 1e-11, "f" );
        check_close( EQ2.g, EQ.g, 1e-11, "g" );
        check_close( EQ2.h, EQ.h, 1e-11, "h" );
        check_close( EQ2.k, EQ.k, 1e-11, "k" );
        check_angle( L2, L, 1e-11, "L" );
      } else {
        dvec3_t P2, V2;
        equinoctial_to_point_and_velocity( EQ2, L2, muS, P2.data(), V2.data() );
        check( rel_diff(P2,O.P) < 1e-12 && rel_diff(V2,O.V) < 1e-12, "polar: same Cartesian state" );
      }

      // equinoctial -> quaternionic (exact): same Cartesian state
      Quaternionic Q3;
      equinoctial_to_quaternionic( EQ, L, Q3 );
      check_close( Q3.q0*Q3.q0+Q3.q1*Q3.q1+Q3.q2*Q3.q2+Q3.q3*Q3.q3, 1.0, 1e-15, "|q|^2 = 1" );
      check( Q3.q0 >= 0, "q0 >= 0" );
      dvec3_t P, V;
      quaternionic_to_point_and_velocity( Q3, muS, P, V );
      check( rel_diff(P,O.P) < 1e-12, "EQ->Quaternionic->P" );
      check( rel_diff(V,O.V) < 1e-12, "EQ->Quaternionic->V" );

      // prograde: Gibbs vector of the quaternion is (h,k), theta = L, and the
      // quaternion is the one of point_and_velocity_to_quaternionic
      if ( !EQ.retrograde ) {
        check_close( Q3.q1/Q3.q0, EQ.h, 1e-13, "h = q1/q0" );
        check_close( Q3.q2/Q3.q0, EQ.k, 1e-13, "k = q2/q0" );
        check( std::abs(Q3.q3) == 0, "q3 = 0" );
        check_close( Q.q1/Q.q0, EQ.h, 1e-11, "h = q1/q0 (Cartesian)" );
        check_close( Q.q2/Q.q0, EQ.k, 1e-11, "k = q2/q0 (Cartesian)" );
        check_angle( Q.theta, L, 1e-11, "theta = L" );
      }

      // round trip equinoctial -> quaternionic -> equinoctial (identity)
      Equinoctial EQ4;
      real_type   L4;
      quaternionic_to_equinoctial( Q3, EQ4, L4 );
      if ( polar ) continue;
      check( EQ4.retrograde == EQ.retrograde, "retrograde flag (round trip)" );
      check_close( EQ4.f, EQ.f, 1e-12, "f (round trip)" );
      check_close( EQ4.g, EQ.g, 1e-12, "g (round trip)" );
      check_close( EQ4.h, EQ.h, 1e-11, "h (round trip)" );
      check_close( EQ4.k, EQ.k, 1e-11, "k (round trip)" );
      check_angle( L4, L, 1e-12, "L (round trip)" );
    }
  }

  void
  test_keplerian_consistency() {
    for ( Keplerian const & K : sample_keplerian(false,12) ) {
      if ( K.i < 0.05 || K.i > pi-0.05 || K.e < 0.01 ) continue;
      for ( real_type th : { -2.5, -0.5, 1.0, 2.8 } ) {
        Orbit O = orbit_from_K( K, th );
        Quaternionic Q;
        point_and_velocity_to_quaternionic( O.P, O.V, muS, Q );
        Equinoctial EQ;
        real_type   L;
        quaternionic_to_equinoctial( Q, EQ, L );
        Keplerian K2;
        real_type th2;
        from_equinoctial_to_Keplerian( EQ, L, K2, th2 );
        check_close( K2.a, K.a, 1e-11, "a" );
        check_close( K2.e, K.e, 1e-11, "e" );
        check_angle( K2.i, K.i, 1e-10, "i" );
        check_angle( K2.Omega, K.Omega, 1e-10, "Omega" );
        check_angle( K2.omega, K.omega, 1e-10, "omega" );
        check_angle( th2, th, 1e-10, "theta" );
        // inclination from the quaternion: q0^2+q3^2 = cos^2(i/2) in the ideal frame
        // of the prograde case
      }
    }
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  void
  test_zero_acceleration() {
    dvec3_t Z( 0, 0, 0 );
    for ( Orbit const & O : sample_orbits(true) ) {
      real_type r  = O.P.norm();
      dvec3_t   h  = O.P.cross(O.V);
      real_type dth = h.norm()/(r*r); // d(true longitude)/dt = |h|/r^2

      real_type dX[6];
      cartesian_eom( O.P, O.V, Z, muS, dX );
      check( rel_diff( dvec3_t(dX[0],dX[1],dX[2]), O.V ) == 0, "dP = V" );
      check( rel_diff( dvec3_t(dX[3],dX[4],dX[5]), -muS*O.P/(r*r*r) ) < 1e-15, "dV = -mu P/r^3" );

      Quaternionic Q;
      point_and_velocity_to_quaternionic( O.P, O.V, muS, Q );
      real_type dQ[8];
      quaternionic_eom( Q, Z, muS, dQ );
      for ( int i = 0; i < 7; ++i ) check( dQ[i] == 0, "quaternionic: only theta moves" );
      check_close( dQ[7], dth, 1e-13, "dtheta/dt = h/r^2" );

      Equinoctial EQ;
      real_type   L;
      quaternionic_to_equinoctial( Q, EQ, L );
      equinoctial_eom( EQ, L, Z, muS, dX );
      for ( int i = 0; i < 5; ++i ) check( dX[i] == 0, "equinoctial: only L moves" );
      check_close( dX[5], dth, 1e-13, "dL/dt = h/r^2" );
    }

    // Keplerian: dM/dt = n = sqrt(mu/a^3), all the other rates vanish
    for ( Keplerian const & K : sample_keplerian(false,12) ) {
      if ( K.e < 0.01 || K.i < 0.01 || K.i > pi-0.01 ) continue;
      for ( real_type M : { -4.0, -1.0, 0.0, 0.3, 2.0, 5.5 } ) {
        real_type dX[6];
        keplerian_eom( K, M, Z, muS, dX );
        for ( int i = 0; i < 5; ++i ) check( dX[i] == 0, "Keplerian: only M moves" );
        check_close( dX[5], std::sqrt(muS/power3(K.a)), 1e-15, "dM/dt = n" );
      }
    }
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  // d/ds conv(X + s dX) at s=0 by a 5-point stencil, with a step of 1e-4 in
  // the units of the elements
  template <typename Conv>
  void
  mapped_rate( Conv && conv, real_type const * dX, int n, real_type & dP_err_scale, dvec3_t & dP, dvec3_t & dV ) {
    real_type m = 0;
    for ( int i = 0; i < n; ++i ) m = std::max( m, std::abs(dX[i]) );
    dP_err_scale = m;
    real_type h = 1e-4/m;
    using SV = Eigen::Matrix<real_type,6,1>;
    SV d = diff5( [&]( real_type s ) -> SV { return conv(s); }, 0.0, h );
    dP = d.head<3>();
    dV = d.tail<3>();
  }

  void
  test_rates_vs_cartesian() {
    Rand Rnd( 4242 );
    int  cnt = 0;
    for ( Orbit const & O : sample_orbits(true) ) {
      ++cnt;
      dvec3_t Trtn = Rnd.vec( -3e-4, 3e-4 );
      real_type ref[6];
      cartesian_eom( O.P, O.V, Trtn, muS, ref );
      dvec3_t refP( ref[0], ref[1], ref[2] ), refV( ref[3], ref[4], ref[5] );
      check( rel_diff( refV, -muS*O.P/power3(O.P.norm()) ) > 0, "perturbation is not zero" );

      auto compare = [&]( char const * name, dvec3_t const & dP, dvec3_t const & dV ) {
        real_type eP = rel_diff( dP, refP );
        real_type eV = rel_diff( dV, refV );
        check( eP < 1e-6, fmt::format( "{} rate -> dP/dt: rel. diff {:.3g}", name, eP ) );
        check( eV < 1e-6, fmt::format( "{} rate -> dV/dt: rel. diff {:.3g}", name, eV ) );
      };

      real_type sc;
      dvec3_t   dP, dV;

      // quaternionic
      {
        Quaternionic Q;
        point_and_velocity_to_quaternionic( O.P, O.V, muS, Q );
        real_type dQ[8];
        quaternionic_eom( Q, Trtn, muS, dQ );
        auto conv = [&]( real_type s ) {
          Quaternionic Qs{ Q.p+s*dQ[0], Q.f+s*dQ[1], Q.g+s*dQ[2], Q.q0+s*dQ[3],
                           Q.q1+s*dQ[4], Q.q2+s*dQ[5], Q.q3+s*dQ[6], Q.theta+s*dQ[7] };
          dvec3_t P, V;
          quaternionic_to_point_and_velocity( Qs, muS, P, V );
          Eigen::Matrix<real_type,6,1> x; x << P, V; return x;
        };
        mapped_rate( conv, dQ, 8, sc, dP, dV );
        compare( "quaternionic", dP, dV );

        // norm of q is preserved: q . dq/dt = 0
        real_type qdq = Q.q0*dQ[3]+Q.q1*dQ[4]+Q.q2*dQ[5]+Q.q3*dQ[6];
        real_type sq  = std::abs(dQ[3])+std::abs(dQ[4])+std::abs(dQ[5])+std::abs(dQ[6]);
        check( std::abs(qdq) <= 1e-15*(sq+1e-300), fmt::format( "q.dq = {:.3g}, |dq| = {:.3g}", qdq, sq ) );

        // the same through an equinoctial state (also retrograde / equatorial)
        Equinoctial EQ;
        real_type   L;
        quaternionic_to_equinoctial( Q, EQ, L );
        real_type dE[6];
        equinoctial_eom( EQ, L, Trtn, muS, dE );
        auto convE = [&]( real_type s ) {
          Equinoctial Es{ EQ.p+s*dE[0], EQ.f+s*dE[1], EQ.g+s*dE[2], EQ.h+s*dE[3], EQ.k+s*dE[4], EQ.retrograde };
          dvec3_t P, V;
          equinoctial_to_point_and_velocity( Es, L+s*dE[5], muS, P.data(), V.data() );
          Eigen::Matrix<real_type,6,1> x; x << P, V; return x;
        };
        mapped_rate( convE, dE, 6, sc, dP, dV );
        compare( EQ.retrograde ? "equinoctial (retrograde)" : "equinoctial", dP, dV );

        // independent transcription of the prograde equations of the Astro project
        if ( !EQ.retrograde ) {
          real_type sL = std::sin(L), cL = std::cos(L);
          real_type w = 1+EQ.f*cL+EQ.g*sL, s2 = 1+EQ.h*EQ.h+EQ.k*EQ.k, chi = EQ.h*sL-EQ.k*cL;
          real_type q = std::sqrt(EQ.p/muS);
          real_type ar = Trtn(0), at = Trtn(1), an = Trtn(2);
          real_type x[6] = {
            2*q*EQ.p/w*at,
            q*(ar*sL+((w+1)*cL+EQ.f)*at/w-EQ.g*chi*an/w),
            q*(-ar*cL+((w+1)*sL+EQ.g)*at/w+EQ.f*chi*an/w),
            q*s2*cL*an/(2*w),
            q*s2*sL*an/(2*w),
            std::sqrt(muS*EQ.p)*(w/EQ.p)*(w/EQ.p)+q*chi*an/w
          };
          for ( int i = 0; i < 6; ++i )
            check( std::abs(x[i]-dE[i]) <= 1e-13*(std::abs(dE[5])+std::abs(dE[i])), fmt::format("equinoctial_eom[{}] vs Astro", i) );
        }

        // Keplerian (regular orbits only)
        Keplerian K;
        real_type theta, M0;
        Equinoctial EQd;
        real_type   Ld;
        point_and_velocity_to_Equinoctial_and_Keplerian( O.P, O.V, muS, EQd, Ld, K, theta, M0 );
        if ( K.e > 0.02 && std::sin(K.i) > 0.05 && K.a > 0 ) {
          real_type dK[6];
          keplerian_eom( K, M0, Trtn, muS, dK );
          auto convK = [&]( real_type s ) {
            Keplerian Ks{ K.a+s*dK[0], K.e+s*dK[1], K.i+s*dK[2], K.Omega+s*dK[3], K.omega+s*dK[4] };
            real_type M  = M0+s*dK[5];
            real_type th = mean_anomaly_to_true_anomaly( M, Ks.e );
            dvec3_t P, V;
            Keplerian_to_point_and_velocity( Ks, th, muS, P, V );
            Eigen::Matrix<real_type,6,1> x; x << P, V; return x;
          };
          mapped_rate( convK, dK, 6, sc, dP, dV );
          compare( "Keplerian", dP, dV );
        }
      }
    }
    check( cnt > 100, "enough orbits" );
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  //!
  //! Each RTN component of the acceleration alone (isolates the terms of the
  //! Gauss equations; port of ChainRulePerturbed of the Astro project,
  //! Davide Stocco and Enrico Bertolazzi, BSD 2-Clause).
  //!
  void
  test_rates_single_component() {
    for ( Orbit const & O : sample_orbits(true) ) {
      for ( int j = 0; j < 3; ++j ) {
        dvec3_t Trtn = dvec3_t::Zero();
        Trtn(j) = 2e-4;
        real_type ref[6];
        cartesian_eom( O.P, O.V, Trtn, muS, ref );
        dvec3_t refP( ref[0], ref[1], ref[2] ), refV( ref[3], ref[4], ref[5] );
        real_type sc;
        dvec3_t   dP, dV;

        Quaternionic Q;
        point_and_velocity_to_quaternionic( O.P, O.V, muS, Q );
        real_type dQ[8];
        quaternionic_eom( Q, Trtn, muS, dQ );
        auto conv = [&]( real_type s ) {
          Quaternionic Qs{ Q.p+s*dQ[0], Q.f+s*dQ[1], Q.g+s*dQ[2], Q.q0+s*dQ[3],
                           Q.q1+s*dQ[4], Q.q2+s*dQ[5], Q.q3+s*dQ[6], Q.theta+s*dQ[7] };
          dvec3_t P, V;
          quaternionic_to_point_and_velocity( Qs, muS, P, V );
          Eigen::Matrix<real_type,6,1> x; x << P, V; return x;
        };
        mapped_rate( conv, dQ, 8, sc, dP, dV );
        check( rel_diff(dP,refP) < 1e-6 && rel_diff(dV,refV) < 1e-6,
               fmt::format( "quaternionic, component {}: {:.3g} {:.3g}", j, rel_diff(dP,refP), rel_diff(dV,refV) ) );

        Equinoctial EQ;
        real_type   L;
        quaternionic_to_equinoctial( Q, EQ, L );
        real_type dE[6];
        equinoctial_eom( EQ, L, Trtn, muS, dE );
        auto convE = [&]( real_type s ) {
          Equinoctial Es{ EQ.p+s*dE[0], EQ.f+s*dE[1], EQ.g+s*dE[2], EQ.h+s*dE[3], EQ.k+s*dE[4], EQ.retrograde };
          dvec3_t P, V;
          equinoctial_to_point_and_velocity( Es, L+s*dE[5], muS, P.data(), V.data() );
          Eigen::Matrix<real_type,6,1> x; x << P, V; return x;
        };
        mapped_rate( convE, dE, 6, sc, dP, dV );
        check( rel_diff(dP,refP) < 1e-6 && rel_diff(dV,refV) < 1e-6,
               fmt::format( "equinoctial, component {}: {:.3g} {:.3g}", j, rel_diff(dP,refP), rel_diff(dV,refV) ) );
      }
    }
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  //!
  //! Gauge freedom of the ideal frame: a twist of the ideal frame about the
  //! orbit normal, compensated by the in-plane elements, describes the same
  //! orbit (port of QuaternionicGaugeFreedom of the Astro project, Davide
  //! Stocco and Enrico Bertolazzi, BSD 2-Clause).
  //!
  void
  test_gauge_freedom() {
    for ( Keplerian const & K : sample_keplerian(false,6) ) {
      for ( real_type th : { -2.0, 0.3, 1.5 } ) {
        Orbit O = orbit_from_K( K, th );
        Quaternionic Q;
        point_and_velocity_to_quaternionic( O.P, O.V, muS, Q );
        for ( real_type psi : { 0.9, -2.2, pi, 6.0 } ) {
          real_type c = std::cos(psi/2), sn = std::sin(psi/2);
          Quaternionic T = Q;
          // q (x) [cos(psi/2),0,0,sin(psi/2)]
          T.q0 = Q.q0*c - Q.q3*sn;
          T.q1 = Q.q1*c + Q.q2*sn;
          T.q2 = Q.q2*c - Q.q1*sn;
          T.q3 = Q.q3*c + Q.q0*sn;
          T.f  =  std::cos(psi)*Q.f + std::sin(psi)*Q.g;
          T.g  = -std::sin(psi)*Q.f + std::cos(psi)*Q.g;
          T.theta = Q.theta - psi;
          check( T.sanity_check(), "twisted elements are valid" );
          dvec3_t P, V;
          quaternionic_to_point_and_velocity( T, muS, P, V );
          check( rel_diff(P,O.P) < 1e-12 && rel_diff(V,O.V) < 1e-12,
                 fmt::format( "gauge freedom psi={}: {:.3g} {:.3g}", psi, rel_diff(P,O.P), rel_diff(V,O.V) ) );
          // p and the eccentricity are gauge independent
          check_close( T.p, Q.p, 1e-15, "p gauge invariant" );
          check_close( std::hypot(T.f,T.g), std::hypot(Q.f,Q.g), 1e-14, "e gauge invariant" );
        }
      }
    }
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  // integration of the quaternionic and Cartesian flows (RK4) under the same
  // constant RTN acceleration
  void
  test_integration() {
    using V6 = Eigen::Matrix<real_type,6,1>;
    using V8 = Eigen::Matrix<real_type,8,1>;
    dvec3_t Trtn( 2e-5, 5e-5, -3e-5 );
    for ( Keplerian K : {
      Keplerian{ 1.0, 0.3, 0.9,     0.4, 1.0 },
      Keplerian{ 1.0, 0.3, 2.6,     0.4, 1.0 },
      Keplerian{ 1.0, 0.1, pi,      0.0, 0.5 },
      Keplerian{ 1.0, 0.1, 0.0,     0.0, 0.5 },
    } ) {
      Orbit O = orbit_from_K( K, 0.3 );
      auto fC = [&]( V6 const & x ) {
        real_type d[6];
        cartesian_eom( x.head<3>(), x.tail<3>(), Trtn, muS, d );
        return V6( Eigen::Map<V6 const>(d) );
      };
      auto fQ = [&]( V8 const & x ) {
        Quaternionic Q{ x(0), x(1), x(2), x(3), x(4), x(5), x(6), x(7) };
        real_type d[8];
        quaternionic_eom( Q, Trtn, muS, d );
        return V8( Eigen::Map<V8 const>(d) );
      };
      V6 xc; xc << O.P, O.V;
      Quaternionic Q0;
      point_and_velocity_to_quaternionic( O.P, O.V, muS, Q0 );
      V8 xq; xq << Q0.p, Q0.f, Q0.g, Q0.q0, Q0.q1, Q0.q2, Q0.q3, Q0.theta;

      real_type T  = pi2*std::sqrt(power3(K.a)/muS);
      int       N  = 4000;
      real_type dt = 2*T/N; // two revolutions
      for ( int s = 0; s < N; ++s ) {
        V6 k1 = fC(xc), k2 = fC(xc+dt/2*k1), k3 = fC(xc+dt/2*k2), k4 = fC(xc+dt*k3);
        xc += dt/6*(k1+2*k2+2*k3+k4);
        V8 l1 = fQ(xq), l2 = fQ(xq+dt/2*l1), l3 = fQ(xq+dt/2*l2), l4 = fQ(xq+dt*l3);
        xq += dt/6*(l1+2*l2+2*l3+l4);
      }
      Quaternionic Q{ xq(0), xq(1), xq(2), xq(3), xq(4), xq(5), xq(6), xq(7) };
      dvec3_t P, V;
      quaternionic_to_point_and_velocity( Q, muS, P, V );
      dvec3_t Pc = xc.head<3>(), Vc = xc.tail<3>();
      check( rel_diff(P,Pc) < 1e-8, fmt::format( "integrated position: {:.3g}", rel_diff(P,Pc) ) );
      check( rel_diff(V,Vc) < 1e-8, fmt::format( "integrated velocity: {:.3g}", rel_diff(V,Vc) ) );
      real_type nq2 = xq(3)*xq(3)+xq(4)*xq(4)+xq(5)*xq(5)+xq(6)*xq(6);
      check( std::abs(nq2-1) < 1e-10, fmt::format( "|q|^2-1 after integration: {:.3g}", nq2-1 ) );
    }
  }

  void
  test_rejections() {
    dvec3_t T( 1e-5, 1e-5, 1e-5 );
    real_type dX[6];
    expect_throw( "circular Keplerian", [&]{ keplerian_eom( Keplerian{1,0,0.5,0,0}, 0.3, T, muS, dX ); } );
    expect_throw( "equatorial Keplerian", [&]{ keplerian_eom( Keplerian{1,0.1,0,0,0}, 0.3, T, muS, dX ); } );
    expect_throw( "hyperbolic Keplerian", [&]{ keplerian_eom( Keplerian{-1,1.5,0.5,0,0}, 0.3, T, muS, dX ); } );
    expect_throw( "radial orbit", []{
      Quaternionic Q;
      point_and_velocity_to_quaternionic( dvec3_t(1,0,0), dvec3_t(1,0,0), muS, Q );
    } );
  }

}

int
main() {
  fmt::print( "test_dynamics\n" );
  guarded( "Cartesian <-> Quaternionic",      []{ test_roundtrip(); } );
  guarded( "quaternion <-> rotation",         []{ test_rotation_quaternion(); } );
  guarded( "Quaternionic <-> Equinoctial",    []{ test_equinoctial_consistency(); } );
  guarded( "Quaternionic -> Keplerian",       []{ test_keplerian_consistency(); } );
  guarded( "zero acceleration",               []{ test_zero_acceleration(); } );
  guarded( "rates vs Cartesian (FD)",         []{ test_rates_vs_cartesian(); } );
  guarded( "rates, one RTN component at a time", []{ test_rates_single_component(); } );
  guarded( "gauge freedom of the ideal frame",[]{ test_gauge_freedom(); } );
  guarded( "integration vs Cartesian",        []{ test_integration(); } );
  guarded( "singular cases rejected",         []{ test_rejections(); } );
  return report( "test_dynamics" );
}

/*--------------------------------------------------------------------------*\
 |  Tests for Lambert solvers and minimum DeltaV transfers                  |
 |                                                                          |
 |   - Lambert (Izzo) and Lambert_Lancaster_Blanchard: the computed         |
 |     velocities are checked by propagating the Keplerian orbit from      |
 |     (R1,V1) for the time of flight (must hit R2 with velocity V2);      |
 |     short/long way, multi-revolution left/right branch, hyperbolic      |
 |   - Lambert_minmax_distances vs a dense sampling of the transfer        |
 |   - minimum_DeltaV / minimum_DeltaV2 vs brute force minimisation over   |
 |     the one-parameter family of Lambert arcs, and W1 propagated for     |
 |     the optimal travel time must reach R2 with velocity W2              |
 |   - global searches: consistency, ordering, no duplicates               |
\*--------------------------------------------------------------------------*/

#include "astro_test_utils.hh"

#include <algorithm>

using namespace astro_test;
using namespace AstroLib;

namespace {

  //! propagate the two-body motion from (R,V) for a time dt
  void
  propagate( dvec3_t const & R, dvec3_t const & V, real_type dt, dvec3_t & R2, dvec3_t & V2 ) {
    Astro A;
    A.setup_using_point_and_velocity( R, V, muS, 0 );
    A.position_and_velocity( dt, R2, V2 );
  }

  //! total angle swept moving from R1 for a time dt (counts revolutions)
  real_type
  swept_angle( dvec3_t const & R, dvec3_t const & V, real_type dt ) {
    Astro A;
    A.setup_using_point_and_velocity( R, V, muS, 0 );
    return A.L_orbital( 0, dt ) - A.L_orbital( 0 );
  }

  struct Geometry { dvec3_t R1, R2; real_type dth; };

  //! random non-degenerate geometry with transfer angle in (0.15, pi-0.15)
  Geometry
  random_geometry( Rand & R ) {
    Geometry G;
    for (;;) {
      G.R1 = R.vec(-1,1); G.R1 *= R(0.5,1.5)/G.R1.norm();
      G.R2 = R.vec(-1,1); G.R2 *= R(0.5,3.0)/G.R2.norm();
      G.dth = std::acos( std::clamp( G.R1.dot(G.R2)/(G.R1.norm()*G.R2.norm()), -1.0, 1.0 ) );
      if ( G.dth > 0.15 && G.dth < m_pi-0.15 ) return G;
    }
  }

  // ---------------------------------------------------------------------------

  void
  test_lambert_single_revolution() {
    Rand R(31);
    int n_hyp = 0;
    for ( int it = 0; it < 120; ++it ) {
      Geometry G = random_geometry(R);
      real_type r1 = G.R1.norm(), r2 = G.R2.norm();
      // reference time: Hohmann-like scale
      real_type a_ref = (r1+r2)/2;
      real_type T_ref = m_pi*std::sqrt(power3(a_ref)/muS);
      real_type tf    = T_ref*R(0.05,1.5); // short tf -> hyperbolic transfers
      for ( int way : { +1, -1 } ) {
        dvec3_t V1, V2, V1b, V2b;
        integer ok = Lambert( G.R1, G.R2, way*tf, 0, muS, V1, V2 );
        if ( !check( ok == 1, fmt::format("Lambert returns 1 (way={})",way) ) ) continue;
        dvec3_t Rp, Vp;
        propagate( G.R1, V1, tf, Rp, Vp );
        check_vec( Rp, G.R2, 1e-8, fmt::format("Lambert: propagated R2 (way={},tf/T={:.3})",way,tf/T_ref) );
        check_vec( Vp, V2,   1e-8, fmt::format("Lambert: propagated V2 (way={})",way) );
        // short way: angular momentum along R1 x R2, long way opposite
        real_type s = G.R1.cross(V1).dot( G.R1.cross(G.R2) );
        check( way > 0 ? s > 0 : s < 0, "Lambert: short/long way orientation" );
        real_type sw = swept_angle( G.R1, V1, tf );
        check_close( sw, way > 0 ? G.dth : m_2pi-G.dth, 1e-7, "Lambert: swept angle" );
        if ( 2*muS/r1 < V1.squaredNorm() ) ++n_hyp;

        // the Lancaster-Blanchard-Gooding solver gives the same solution
        integer ok2 = Lambert_Lancaster_Blanchard( G.R1, G.R2, way*tf, 0, muS, V1b, V2b );
        if ( check( ok2 == 1, "Lambert_Lancaster_Blanchard returns 1" ) ) {
          check_vec( V1b, V1, 1e-8, "Izzo == Lancaster-Blanchard V1" );
          check_vec( V2b, V2, 1e-8, "Izzo == Lancaster-Blanchard V2" );
        }
      }
    }
    check( n_hyp > 5, fmt::format( "some hyperbolic transfers are tested ({})", n_hyp ) );
  }

  // ---------------------------------------------------------------------------

  void
  test_lambert_multi_revolution() {
    Rand R(77);
    int tested = 0;
    for ( int it = 0; it < 80; ++it ) {
      Geometry G = random_geometry(R);
      real_type r1 = G.R1.norm(), r2 = G.R2.norm();
      real_type a_ref = (r1+r2)/2;
      for ( integer m : { 1, 2, 3 } ) {
        // a time of flight surely above the minimum for m revolutions
        real_type tf = 2*m_pi*std::sqrt(power3(a_ref)/muS)*(m+R(0.6,1.5));
        for ( integer branch : { +1, -1 } ) {
          for ( int way : { +1, -1 } ) {
            dvec3_t V1, V2, V1b, V2b;
            integer ok = Lambert( G.R1, G.R2, way*tf, branch*m, muS, V1, V2 );
            if ( ok != 1 ) continue; // no solution for this (tf,m): allowed
            ++tested;
            dvec3_t Rp, Vp;
            propagate( G.R1, V1, tf, Rp, Vp );
            std::string tag = fmt::format( "m={} branch={} way={}", m, branch, way );
            check_vec( Rp, G.R2, 1e-7, "multi-rev Lambert: propagated R2 "+tag );
            check_vec( Vp, V2,   1e-7, "multi-rev Lambert: propagated V2 "+tag );
            check( V1.squaredNorm() < 2*muS/r1, "multi-rev transfer is elliptic" );
            real_type sw = swept_angle( G.R1, V1, tf );
            check_close( sw, (way > 0 ? G.dth : m_2pi-G.dth) + m*m_2pi, 1e-7, "multi-rev swept angle "+tag );

            integer ok2 = Lambert_Lancaster_Blanchard( G.R1, G.R2, way*tf, branch*m, muS, V1b, V2b );
            if ( ok2 == 1 ) {
              check_vec( V1b, V1, 1e-7, "multi-rev Izzo == Lancaster-Blanchard "+tag );
            }
          }
        }
        // the two branches are different solutions
        dvec3_t VL1, VL2, VR1, VR2;
        if ( Lambert( G.R1, G.R2, tf, m, muS, VR1, VR2 ) == 1 &&
             Lambert( G.R1, G.R2, tf, -m, muS, VL1, VL2 ) == 1 ) {
          check( (VR1-VL1).norm() > 1e-6*VR1.norm(), "left and right branches differ" );
        }
      }
    }
    check( tested > 100, fmt::format( "multi-revolution cases tested: {}", tested ) );

    // too short time of flight for m revolutions: no solution
    {
      dvec3_t R1(1,0,0), R2(0,1.2,0), V1, V2;
      real_type tf = 0.3*2*m_pi*std::sqrt(1/muS);
      check( Lambert_Lancaster_Blanchard( R1, R2, tf, 2, muS, V1, V2 ) != 1, "no multi-rev solution for short tf" );
    }
  }

  // ---------------------------------------------------------------------------

  void
  test_minmax_distances() {
    Rand R(5);
    for ( int it = 0; it < 60; ++it ) {
      Geometry G = random_geometry(R);
      real_type r1 = G.R1.norm(), r2 = G.R2.norm();
      real_type a_ref = (r1+r2)/2;
      real_type T_ref = m_pi*std::sqrt(power3(a_ref)/muS);
      integer   m     = it % 5 == 4 ? 1 : 0;
      real_type tf    = m == 0 ? T_ref*R(0.4,2.0) : 2*T_ref*R(1.6,2.5);
      int       way   = it % 2 ? 1 : -1;
      dvec3_t V1, V2;
      if ( Lambert( G.R1, G.R2, way*tf, m, muS, V1, V2 ) != 1 ) continue;
      real_type energy = V1.squaredNorm()/2 - muS/r1;
      real_type a      = -muS/(2*energy);
      real_type dth    = way > 0 ? G.dth : m_2pi - G.dth; // turn angle (> pi for the long way), as passed by Lambert (Izzo)
      real_type dmin, dmax;
      Lambert_minmax_distances( G.R1, r1, G.R2, r2, dth, a, V1, V2, m, muS, dmin, dmax );
      // dense sampling of the transfer
      Astro A;
      A.setup_using_point_and_velocity( G.R1, V1, muS, 0 );
      real_type smin = std::min(r1,r2), smax = std::max(r1,r2);
      int N = 20000;
      for ( int k = 0; k <= N; ++k ) {
        real_type r = A.radius( tf*k/N );
        smin = std::min(smin,r); smax = std::max(smax,r);
      }
      std::string tag = fmt::format( "(way={},m={},e={:.3})", way, m, A.e_orbital() );
      check_close( dmin, smin, 1e-6, "minimum distance "+tag );
      check_close( dmax, smax, 1e-6, "maximum distance "+tag );
    }
  }

  // ---------------------------------------------------------------------------
  //  Stress test ported from PyKEP's lambert_test.cc (c++test/lambert_test.cc,
  //  written for an older API): random geometries in [-2,2]^3, mu = 1,
  //  time of flight in [0.1,100.1], every number of revolutions that admits
  //  a solution, both branches and both directions; every solution is
  //  checked by Keplerian propagation (PyKEP requires max error < 1e-6).
  // ---------------------------------------------------------------------------

  void
  test_lambert_pykep_stress() {
    Rand R(2017);
    real_type const mu = 1;
    real_type err_max = 0, err_acc = 0;
    integer   n_sol = 0, n_lb = 0, max_rev = 0;
    for ( int trial = 0; trial < 4000; ++trial ) {
      dvec3_t R1 = R.vec(-2,2), R2 = R.vec(-2,2);
      real_type ang = std::acos( std::clamp( R1.normalized().dot(R2.normalized()), -1.0, 1.0 ) );
      if ( R1.norm() < 0.05 || R2.norm() < 0.05 || ang < 1e-3 || ang > m_pi-1e-3 ) continue;
      real_type tof = R(0,100) + 0.1;
      int way = R(0,1) < 0.5 ? 1 : -1; // PyKEP: random cw
      for ( integer m = 0; m <= 30; ++m ) {
        bool any = false;
        for ( integer branch : { 1, -1 } ) {
          if ( m == 0 && branch < 0 ) continue;
          dvec3_t V1, V2, Rp, Vp;
          if ( Lambert( R1, R2, way*tof, branch*m, mu, V1, V2 ) != 1 ) continue;
          any = true;
          Astro A;
          A.setup_using_point_and_velocity( R1, V1, mu, 0 );
          A.position_and_velocity( tof, Rp, Vp );
          real_type err = (Rp-R2).norm();
          err_max = std::max( err_max, err ); err_acc += err; ++n_sol;
          max_rev = std::max( max_rev, m );
          check( err < 1e-6*(1+R2.norm()),
                 fmt::format( "PyKEP stress: |r(tof)-R2| = {:.3g} (trial={}, m={}, branch={}, way={})",
                              err, trial, m, branch, way ) );
          check_vec( Vp, V2, 1e-6, "PyKEP stress: arrival velocity" );
          // the Lancaster-Blanchard solver, when it converges, gives the same arc
          dvec3_t W1, W2;
          if ( Lambert_Lancaster_Blanchard( R1, R2, way*tof, branch*m, mu, W1, W2 ) == 1 ) {
            ++n_lb;
            check_vec( W1, V1, 1e-6, fmt::format("PyKEP stress: Izzo == Lancaster-Blanchard (m={},branch={})",m,branch) );
          }
        }
        if ( !any && m > 0 ) break; // no solution with m revolutions -> none with more
      }
    }
    fmt::print( "    PyKEP stress: {} solutions (max revolutions {}), max error {:.3g}, mean {:.3g}; {} cross-checked with Lancaster-Blanchard\n",
                n_sol, max_rev, err_max, n_sol > 0 ? err_acc/n_sol : 0.0, n_lb );
    check( n_sol > 20000, fmt::format( "PyKEP stress: enough solutions ({})", n_sol ) );
    check( max_rev >= 10, fmt::format( "PyKEP stress: many revolutions reached ({})", max_rev ) );
  }

  // ---------------------------------------------------------------------------
  //  minimum DeltaV
  // ---------------------------------------------------------------------------

  //! DV1, DV2 for the Lambert arc parametrized by the chordal velocity wc
  //! (Avanzini): W1 = wc*c + (K/wc)*r1, W2 = wc*c - (K/wc)*r2
  struct ArcDV { real_type DV1, DV2; dvec3_t W1, W2; };

  ArcDV
  arc_dv( real_type wc, dvec3_t const & R1, dvec3_t const & V1, dvec3_t const & R2, dvec3_t const & V2 ) {
    dvec3_t   ch = (R2-R1).normalized();
    real_type c  = (R2-R1).norm();
    real_type K  = muS*c/(R1.norm()*R2.norm()+R1.dot(R2));
    ArcDV res;
    res.W1  = wc*ch + (K/wc)*R1.normalized();
    res.W2  = wc*ch - (K/wc)*R2.normalized();
    res.DV1 = (V1-res.W1).norm();
    res.DV2 = (V2-res.W2).norm();
    return res;
  }

  //! brute force minimum over wc in (-inf,0) U (0,inf) of fun(arc)
  template <typename FUN>
  real_type
  brute_force_min( FUN && fun, dvec3_t const & R1, dvec3_t const & V1, dvec3_t const & R2, dvec3_t const & V2 ) {
    real_type vs   = std::sqrt(muS/R1.norm());
    real_type best = 1e300, wbest = 0;
    for ( int sgn : { -1, 1 } ) {
      for ( int k = 0; k <= 6000; ++k ) {
        real_type wc = sgn*vs*std::pow( 10.0, -2.5 + 5.0*k/6000 );
        real_type v  = fun( arc_dv( wc, R1, V1, R2, V2 ) );
        if ( v < best ) { best = v; wbest = wc; }
      }
    }
    // golden section refinement around the best sample
    real_type a = wbest*0.995, b = wbest*1.005;
    if ( a > b ) std::swap(a,b);
    for ( int k = 0; k < 200; ++k ) {
      real_type x1 = b - 0.618033988749895*(b-a), x2 = a + 0.618033988749895*(b-a);
      if ( fun(arc_dv(x1,R1,V1,R2,V2)) < fun(arc_dv(x2,R1,V1,R2,V2)) ) b = x2; else a = x1;
    }
    return std::min( best, fun( arc_dv( (a+b)/2, R1, V1, R2, V2 ) ) );
  }

  void
  test_minimum_DeltaV() {
    std::vector<Keplerian> orbits = sample_keplerian( false, 10, 99 );
    Rand R(11);
    int n_extra = 0;
    for ( int it = 0; it < 80; ++it ) {
      Keplerian const & Ka = orbits[ it % orbits.size() ];
      Keplerian const & Kb = orbits[ (3*it+1) % orbits.size() ];
      if ( Ka.a > 6 || Kb.a > 6 ) continue;
      dvec3_t R1, V1, R2, V2;
      Keplerian_to_point_and_velocity( Ka, R(-pi,pi), muS, R1, V1 );
      Keplerian_to_point_and_velocity( Kb, R(-pi,pi), muS, R2, V2 );
      real_type ang = std::acos( std::clamp( R1.normalized().dot(R2.normalized()), -1.0, 1.0 ) );
      if ( ang < 0.1 || ang > m_pi-0.1 ) continue;

      // sum of the impulses
      real_type DV1, DV2;
      minimum_DeltaV_extra extra;
      real_type DV = minimum_DeltaV( muS, R1, V1, R2, V2, DV1, DV2, &extra );
      real_type BF = brute_force_min( []( ArcDV const & A ) { return A.DV1+A.DV2; }, R1, V1, R2, V2 );
      check_close( DV, BF, 1e-7, fmt::format("minimum_DeltaV == brute force (it={})",it) );
      check_close( DV1+DV2, DV, 1e-12, "DV = DV1+DV2" );
      check_close( (V1-extra.W1).norm(), DV1, 1e-9, "|V1-W1| = DV1" );
      check_close( (V2-extra.W2).norm(), DV2, 1e-9, "|V2-W2| = DV2" );

      // W1 is a ballistic arc reaching R2 with velocity W2 after the optimal time
      if ( extra.W1.squaredNorm() < 2*muS/R1.norm() && std::isfinite(extra.optimal_travel_time) ) {
        ++n_extra;
        dvec3_t Rp, Vp;
        propagate( R1, extra.W1, extra.optimal_travel_time, Rp, Vp );
        std::string tag = fmt::format( "(long={},left={})", extra.long_path, extra.left_branch );
        check_vec( Rp, R2, 1e-7, "optimal arc reaches R2 "+tag );
        check_vec( Vp, extra.W2, 1e-7, "optimal arc arrives with W2 "+tag );
        Astro T;
        T.setup_using_point_and_velocity( R1, extra.W1, muS, 0 );
        check_close( extra.period, T.period(), 1e-10, "transfer period" );
        // the Lambert solver with that time of flight gives back W1
        dvec3_t L1, L2;
        real_type tof = extra.optimal_travel_time;
        int way = R1.cross(extra.W1).dot(R1.cross(R2)) > 0 ? 1 : -1;
        if ( tof < T.period() && Lambert( R1, R2, way*tof, 0, muS, L1, L2 ) == 1 )
          check_vec( L1, extra.W1, 1e-7, "Lambert(optimal time) == W1" );
      }

      // sum of the squares
      real_type Q1, Q2;
      real_type DVq = minimum_DeltaV2( muS, R1, V1, R2, V2, Q1, Q2 );
      real_type BFq = brute_force_min( []( ArcDV const & A ) { return A.DV1*A.DV1+A.DV2*A.DV2; }, R1, V1, R2, V2 );
      check_close( DVq, BFq, 1e-7, fmt::format("minimum_DeltaV2 == brute force (it={})",it) );
      check_close( Q1*Q1+Q2*Q2, DVq, 1e-10, "DV2 = DV1^2+DV2^2" );
      check( DVq <= power2(DV) + 1e-12, "min(DV1^2+DV2^2) <= (DV1+DV2)^2 at the DV optimum" );
    }
    check( n_extra > 20, fmt::format("optimal arcs checked by propagation: {}", n_extra) );
  }

  // ---------------------------------------------------------------------------

  void
  test_global_searches() {
    Astro Earth, Mars;
    Earth.setup_Keplerian( "Earth", 0, 1.0,   0.0167, 0.0,  1.796, 0.0001, 0.1, muS );
    Mars .setup_Keplerian( "Mars",  0, 1.524, 0.0934, 0.865, 5.0,  0.0323, 2.0, muS );

    // over the angles
    for ( int variant : { 1, 2 } ) {
      std::vector<DV_collect> v;
      if ( variant == 1 ) global_minimum_DeltaV ( Earth, Mars, v, 24, 400, nullptr );
      else                global_minimum_DeltaV2( Earth, Mars, v, 24, 400, nullptr );
      std::string tag = variant == 1 ? "global_minimum_DeltaV" : "global_minimum_DeltaV2";
      check( !v.empty(), tag+" finds candidates" );
      for ( size_t i = 0; i < v.size(); ++i ) {
        dvec3_t P1, V1, P2, V2;
        Earth.position_by_L( v[i].L_from, P1 ); Earth.velocity_by_L( v[i].L_from, V1 );
        Mars .position_by_L( v[i].L_to,   P2 ); Mars .velocity_by_L( v[i].L_to,   V2 );
        real_type a, b;
        real_type DV = variant == 1 ? minimum_DeltaV( muS, P1, V1, P2, V2, a, b ) : minimum_DeltaV2( muS, P1, V1, P2, V2, a, b );
        check_close( v[i].DV, DV, 1e-12, tag+" stored DV consistent" );
        if ( i > 0 ) check( v[i-1].DV <= v[i].DV, tag+" sorted by DV" );
        for ( size_t j = 0; j < i; ++j ) {
          bool dup = std::abs(std::remainder(v[i].L_from-v[j].L_from,m_2pi)) <= 10*m_pi/360 &&
                     std::abs(std::remainder(v[i].L_to  -v[j].L_to,  m_2pi)) <= 10*m_pi/360;
          check( !dup, tag+" no duplicates" );
        }
      }
      // the best candidate is not worse than a dense grid search (up to the HJ tolerance)
      real_type grid = 1e300;
      for ( int i = 0; i < 90; ++i ) for ( int j = 0; j < 90; ++j ) {
        dvec3_t P1, V1, P2, V2;
        Earth.position_by_L( i*m_2pi/90, P1 ); Earth.velocity_by_L( i*m_2pi/90, V1 );
        Mars .position_by_L( j*m_2pi/90, P2 ); Mars .velocity_by_L( j*m_2pi/90, V2 );
        real_type a, b;
        real_type DV = variant == 1 ? minimum_DeltaV( muS, P1, V1, P2, V2, a, b ) : minimum_DeltaV2( muS, P1, V1, P2, V2, a, b );
        grid = std::min( grid, DV );
      }
      if ( !v.empty() ) check( v.front().DV <= grid*(1+1e-3), fmt::format("{} best {:.8g} <= grid {:.8g}", tag, v.front().DV, grid) );
    }

    // over the time (who = 0, -1, +1)
    real_type t_begin = 0, t_end = 900, delta_t = 30;
    for ( integer who : { 0, -1, 1 } ) {
      std::vector<minimum_DeltaV_trip> trips;
      minimum_DeltaV( who, t_begin, t_end, delta_t, Earth, Mars, trips, 1.0, 0.01, 1.0, 400 );
      check( !trips.empty(), fmt::format("minimum_DeltaV(who={}) finds trips",who) );
      for ( size_t i = 0; i < trips.size(); ++i ) {
        minimum_DeltaV_trip const & T = trips[i];
        check( T.t_begin >= t_begin && T.t_end <= t_end && T.t_begin < T.t_end, "trip inside the window" );
        dvec3_t P1, V1, P2, V2, W1, W2;
        Earth.position_and_velocity( T.t_begin, P1, V1 );
        Mars .position_and_velocity( T.t_end,   P2, V2 );
        check_vec( P1, T.P1, 1e-14, "trip P1" );
        check_vec( P2, T.P2, 1e-14, "trip P2" );
        check( Lambert( P1, P2, T.t_end-T.t_begin, 0, muS, W1, W2 ) == 1, "trip Lambert ok" );
        check_vec( W1, T.W1, 1e-10, "trip W1 is the Lambert velocity" );
        check_close( T.DeltaV1, (V1-W1).norm(), 1e-10, "trip DeltaV1" );
        check_close( T.DeltaV(), T.DeltaV1+T.DeltaV2, 1e-15, "trip DeltaV()" );
        if ( i > 0 ) check( trips[i-1].t_end <= T.t_end, "trips sorted by arrival" );
        for ( size_t j = 0; j < i; ++j )
          check( !( std::abs(trips[j].t_end-T.t_end) <= 1.0 && std::abs(trips[j].t_begin-T.t_begin) <= 1.0 ), "no duplicated trips" );
      }
    }

    // global search over time
    {
      std::vector<minimum_DeltaV_trip> trips;
      global_minimum_DeltaV( Earth, Mars, 0, 2000, 0.01, 1.0, 16, 200, trips, nullptr );
      check( !trips.empty(), "global_minimum_DeltaV(time) finds trips" );
      for ( size_t i = 1; i < trips.size(); ++i )
        check( trips[i-1].DeltaV() <= trips[i].DeltaV(), "global trips sorted by DV" );
      for ( auto const & T : trips ) {
        check( T.t_begin < T.t_end, "global trip ordered times" );
        check( std::isfinite(T.DeltaV()), "global trip finite DV" );
      }
    }
  }

}

int
main() {
  fmt::print( "test_lambert\n" );
  guarded( "Lambert single revolution", []{ test_lambert_single_revolution(); } );
  guarded( "Lambert multi revolution",  []{ test_lambert_multi_revolution(); } );
  guarded( "Lambert PyKEP stress test", []{ test_lambert_pykep_stress(); } );
  guarded( "Lambert min/max distances", []{ test_minmax_distances(); } );
  guarded( "minimum DeltaV",            []{ test_minimum_DeltaV(); } );
  guarded( "global searches",           []{ test_global_searches(); } );
  return report( "test_lambert" );
}

/*--------------------------------------------------------------------------*\
 |  Tests for Environment.hxx, the new constants of Units.hxx and the       |
 |  sanity checks of Kepler.hxx / Dynamics.hxx                              |
 |                                                                          |
 |   - planetary constants, unit factors, J2000 elements of Earth/Moon      |
 |   - J2 as the gradient of its potential, drag against the relative       |
 |     velocity, inertial -> RTN acceleration fed to the Gauss equations    |
 |   - Julian dates (known values, round trips)                             |
 |   - SunAnalytic: unit norm, equinox/solstice directions, derivative      |
 |   - Earth dipole field: formula, scaling, divergence                     |
 |   - sanity_check / is_singular, eccentricity_vector                      |
 |  Ported from the tests of Astro (https://github.com/StoccoDavide/Astro), |
 |  Copyright (c) 2025 Davide Stocco and Enrico Bertolazzi, BSD 2-Clause.   |
\*--------------------------------------------------------------------------*/

#include "astro_test_utils.hh"

using namespace astro_test;
using namespace AstroLib;

namespace {

  constexpr real_type deg = pi/180;

  // ---------------------------------------------------------------------------
  void
  test_constants() {
    // Sun: same value of the pre-existing constant, factor identities
    check_close( muSun_km3s2, 1.32712440018E11, 1e-15, "muSun_km3s2 (Astro-main Sun_mu_KM3_S2)" );
    check_close( muSun_UA3DAY2, muSun_km3s2*km3s2_to_UA3DAY2, 1e-15, "muSun_UA3DAY2 via km3s2_to_UA3DAY2" );
    check_close( km3s2_to_UA3DAY2*UA3DAY2_to_km3s2, 1.0, 1e-15, "km3s2 <-> UA3DAY2 inverse" );
    check_close( km3s2_to_km3DAY2, 86400.0*86400.0, 1e-15, "km3s2_to_km3DAY2" );
    // independent computation of the factor
    real_type f = 86400.0*86400.0/( one_UA_to_km*one_UA_to_km*one_UA_to_km );
    check_close( km3s2_to_UA3DAY2, f, 1e-14, "km3s2_to_UA3DAY2 (independent)" );

    // Earth, Moon
    check_close( muEarth_km3s2,   398600.4418, 1e-15, "muEarth" );
    check_close( muEarth_UA3DAY2, muEarth_km3s2*km3s2_to_UA3DAY2, 1e-15, "muEarth UA3DAY2" );
    check_close( muEarth_km3DAY2, muEarth_km3s2*7464960000.0, 1e-15, "muEarth km3DAY2" );
    check_close( radiusEarth_UA*one_UA_to_km, radiusEarth_km, 1e-14, "Earth radius UA<->km" );
    check_close( radiusSun_UA*one_UA_to_km,   radiusSun_km,   1e-14, "Sun radius UA<->km" );
    check_close( radiusMoon_UA*one_UA_to_km,  radiusMoon_km,  1e-14, "Moon radius UA<->km" );
    check_close( muMoon_km3s2, 4902.800066, 1e-14, "muMoon km3/s2 (DE430/GRAIL)" );
    check_close( muMoon_UA3DAY2, muMoon_km3s2*km3s2_to_UA3DAY2, 1e-15, "muMoon UA3DAY2" );
    // mu/M = G: same for the three bodies within the accuracy of the data
    real_type const G = 6.6743e-20; // km^3/(kg s^2)
    check_close( muEarth_km3s2/massEarth_kg/G, 1.0, 2e-4, "G from the Earth" );
    check_close( muMoon_km3s2 /massMoon_kg /G, 1.0, 2e-4, "G from the Moon" );
    check_close( muSun_km3s2  /massSun_kg  /G, 1.0, 2e-4, "G from the Sun" );
    check_close( massEarth_kg/massMoon_kg, 81.3, 2e-3, "Earth/Moon mass ratio" );
    check_close( J2Earth, 1.08262668e-3, 1e-15, "J2 of the Earth" );
    // Julian date of J2000
    check_close( J2000_JD-2400000.5, J2000_MJD, 1e-16, "J2000 JD vs MJD" );
    // Moon around the Earth: a = 384400 km
    Keplerian KM = moon_keplerian_J2000();
    check_close( UA_to_km(KM.a), 384400.0, 2e-4, "Moon semi-major axis" );
    check_close( KM.e, 0.0549006, 1e-15, "Moon e" );
    check_close( KM.i, 5.145396*deg, 1e-15, "Moon i" );
    check_close( KM.Omega, 125.1228*deg, 1e-15, "Moon Omega" );
    check_close( KM.omega, 318.0634*deg, 1e-15, "Moon omega" );
    check( KM.sanity_check() && KM.is_nonsingular(), "Moon elements are valid and nonsingular" );
    // sidereal period of the Moon from the Earth+Moon mu: 27.32 days
    real_type T = 2*pi*std::sqrt( KM.a*KM.a*KM.a/(muEarth_UA3DAY2+muMoon_UA3DAY2) );
    check_close( T, 27.32, 2e-3, "Moon sidereal period [days]" );
    // Earth around the Sun: period 365.25 days
    Keplerian KE = earth_keplerian_J2000();
    check_close( KE.a, 1.00000011, 1e-15, "Earth a" );
    check_close( KE.e, 0.01671022, 1e-15, "Earth e" );
    check_close( KE.i, 0.00005*deg, 1e-15, "Earth i" );
    check_close( KE.Omega, -11.26064*deg, 1e-15, "Earth Omega" );
    check_close( KE.omega, 114.20783*deg, 1e-15, "Earth omega = varpi - Omega" );
    check( KE.sanity_check(), "Earth elements are valid" );
    check( KE.is_nonsingular() && KE.is_singular(1e-5), "Earth i = 5e-5 deg: singular only with a loose tolerance" );
    check_close( Earth_M0_J2000_deg, 357.51716, 1e-15, "Earth M0 = L - varpi" );
    check_close( Moon_M0_J2000_deg, 134.96340251, 1e-15, "Moon M0 deg" );
    real_type TE = 2*pi*std::sqrt( KE.a*KE.a*KE.a/muSun_UA3DAY2 );
    check_close( TE, 365.25, 2e-4, "Earth period [days]" );

    // gravity_kg_UA_DAY2 and oneNewton_to_kg_UA_DAY2 (see also the extra tests)
    check_close( EarthMagneticMoment_Tm3, 7.96e15, 1e-15, "dipole moment" );
  }

  // ---------------------------------------------------------------------------
  // J2 and drag
  // ---------------------------------------------------------------------------
  void
  test_j2_gradient() {
    // Phi = -mu J2 R^2 P2(z/r) / r^3, P2(s) = (3 s^2 - 1)/2 ; a = +grad(Phi)
    real_type const R_PLANET{0.92}, J2{1.08263e-3};
    Environment env;
    env.j2 = J2; env.planet_radius = R_PLANET;
    check( env.drag == 0 && env.planet_rate == 0 && !env.j2_mean_inplane, "default flags" );
    auto potential = [&]( dvec3_t const & r ) {
      real_type n = r.norm(), s = r.z()/n;
      return -J2*R_PLANET*R_PLANET*0.5*(3*s*s-1)/(n*n*n);
    };
    dvec3_t P(0.6,-0.5,0.62), V(0.3,0.7,-0.4);
    dvec3_t a = env.acceleration( P, V, 1.0 );
    real_type h = 1e-6;
    for ( int c = 0; c < 3; ++c ) {
      dvec3_t dr = dvec3_t::Zero(); dr(c) = h;
      real_type g = ( potential(P+dr) - potential(P-dr) )/(2*h);
      check( std::abs(a(c)-g) < 1e-10, fmt::format( "J2 = grad(potential), comp {}: {:.3g}", c, a(c)-g ) );
    }
    // linear in mu, quadratic in R, independent of the velocity
    dvec3_t a2 = env.acceleration( P, dvec3_t(-1,2,3), 2.5 );
    check_vec( a2, 2.5*a, 1e-14, "J2 acceleration ~ mu and independent of v" );
    // equatorial point: purely radial, a = +1.5 J2 mu R^2 / r^4 toward the centre (negative)
    dvec3_t Pe(1.3,0.4,0.0);
    dvec3_t ae = env.acceleration( Pe, V, 1.0 );
    real_type r = Pe.norm();
    check( std::abs( ae.z() ) == 0, "equatorial: no z component" );
    check_vec( ae, -1.5*J2*R_PLANET*R_PLANET/(r*r*r*r)*Pe/r, 1e-14, "equatorial J2" );
  }

  void
  test_j2_rtn() {
    // RTN components: -eps [1-3 rz^2, 2 rz tz, 2 rz hz]; mean_inplane drops
    // -eps [3/2 (tz^2-rz^2), 2 rz tz, 0]
    real_type const mu = muEarth_km3s2;
    Environment env;
    env.j2 = J2Earth; env.planet_radius = radiusEarth_km;
    Environment envm = env; envm.j2_mean_inplane = true;
    Rand Rnd(31);
    for ( Keplerian const & K0 : sample_keplerian(false,10) ) {
      Keplerian K = K0;
      K.a = Rnd(6900,9000); K.e = Rnd(0.0,0.3);
      for ( real_type th : { -2.0, 0.1, 1.3, 2.9 } ) {
        dvec3_t P, V;
        Keplerian_to_point_and_velocity( K, th, mu, P, V );
        dvec3_t Dr, Dt, Dn;
        point_and_velocity_to_Frenet_RTN( P, V, Dr, Dt, Dn );
        real_type rr = P.norm();
        real_type eps = 1.5*J2Earth*mu*radiusEarth_km*radiusEarth_km/(rr*rr*rr*rr);
        real_type rz = Dr.z(), tz = Dt.z(), hz = Dn.z();
        dvec3_t full; full << -eps*(1-3*rz*rz), -eps*2*rz*tz, -eps*2*rz*hz;
        dvec3_t drop; drop << -eps*1.5*(tz*tz-rz*rz), -eps*2*rz*tz, 0;
        dvec3_t a_rtn  = env.acceleration_rtn( P, V, mu );
        dvec3_t am_rtn = envm.acceleration_rtn( P, V, mu );
        check_vec( a_rtn,  full,        1e-13, "J2 in RTN" );
        check_vec( am_rtn, full-drop,   1e-13, "J2 mean in-plane in RTN" );
        check( std::abs( am_rtn(1) ) < 1e-13*eps, "mean in-plane: no tangential component" );
        check( std::abs( am_rtn(2)-a_rtn(2) ) < 1e-13*eps, "mean in-plane keeps the normal component" );
        // inertial <-> RTN round trip
        dvec3_t back;
        point_and_velocity_Trtn_to_Txyz( P, V, a_rtn, back );
        check_vec( back, env.acceleration( P, V, mu ), 1e-14, "RTN -> inertial" );
      }
    }
  }

  void
  test_drag() {
    // port of DragOpposesTheRelativeVelocity
    Environment env;
    env.drag = 5.0e-7; env.drag_radius = 0.98; env.scale_height = 0.0085; env.planet_rate = 0.0667;
    dvec3_t P(0.98,0,0), V(0,1.01,0);
    dvec3_t a = env.acceleration( P, V, 1.0 );
    dvec3_t vr( 0, 1.01-0.0667*0.98, 0 );
    check( std::abs( a.y() + 0.5*5.0e-7*vr.norm()*vr.y() ) < 1e-18, "drag magnitude at the reference radius" );
    check( std::abs( a.x() ) < 1e-20 && std::abs( a.z() ) < 1e-20, "drag along v_r only" );
    check( a.dot(vr) < 0, "drag opposes the relative velocity" );
    // exponential density: one scale height above r0 the density is 1/e
    dvec3_t P2( 0.98+0.0085, 0, 0 ), V2( 0, 1.01, 0 );
    dvec3_t a2 = env.acceleration( P2, V2, 1.0 );
    dvec3_t vr2( 0, 1.01-0.0667*P2.x(), 0 );
    check_close( a2.y(), -0.5*5.0e-7*std::exp(-1.0)*vr2.norm()*vr2.y(), 1e-14, "exponential atmosphere" );
    // co-rotating satellite (v = omega z x r): no drag
    dvec3_t Pc(0.7,0.2,0.3), Vc = 0.0667*dvec3_t(0,0,1).cross(Pc);
    check( env.acceleration( Pc, Vc, 1.0 ).norm() < 1e-18, "no drag if v is the atmosphere velocity" );
    // no rotation: a = -1/2 drag rho |v| v
    Environment e0; e0.drag = 1e-3; e0.drag_radius = 1; e0.scale_height = 0.1;
    dvec3_t v0(0.3,-0.2,0.5), p0(1,0,0);
    check_vec( e0.acceleration( p0, v0, 1.0 ), -0.5*1e-3*v0.norm()*v0, 1e-14, "drag without rotation" );
    // superposition of J2 and drag
    Environment both = env; both.j2 = 1e-3; both.planet_radius = 0.9;
    Environment onlyj2 = both; onlyj2.drag = 0;
    Environment onlydr = both; onlydr.j2 = 0;
    dvec3_t Pb(0.6,-0.5,0.62), Vb(0.3,0.7,-0.4);
    check_vec( both.acceleration(Pb,Vb,1.0), onlyj2.acceleration(Pb,Vb,1.0)+onlydr.acceleration(Pb,Vb,1.0), 1e-14, "J2 + drag" );
    check( Environment{}.acceleration(Pb,Vb,1.0).norm() == 0, "default environment: no perturbation" );
  }

  // RTN acceleration of the environment in the equations of motion: the rates
  // of the elements must be those of the Cartesian flow with the same acceleration
  void
  test_environment_in_eom() {
    real_type const mu = muEarth_km3s2;
    Environment env;
    env.j2 = J2Earth; env.planet_radius = radiusEarth_km;
    env.drag = 1e-8; env.drag_radius = 7000.0; env.scale_height = 60.0; env.planet_rate = 7.2921159e-5;
    Rand Rnd(5);
    for ( int n = 0; n < 12; ++n ) {
      Keplerian K;
      K.a = Rnd(6950,7050); K.e = Rnd(0.001,0.02); K.i = Rnd(0.2,pi-0.2);
      K.Omega = Rnd(-pi,pi); K.omega = Rnd(-pi,pi);
      real_type th = Rnd(-pi,pi);
      dvec3_t P, V;
      Keplerian_to_point_and_velocity( K, th, mu, P, V );
      dvec3_t axyz = env.acceleration( P, V, mu );
      dvec3_t Trtn = env.acceleration_rtn( P, V, mu );
      check( axyz.norm() > 1e-9, "non negligible perturbation" );

      real_type dX[6];
      cartesian_eom( P, V, Trtn, mu, dX );
      dvec3_t dP(dX[0],dX[1],dX[2]), dV(dX[3],dX[4],dX[5]);
      check_vec( dP, V, 1e-15, "cartesian_eom: dP = V" );
      check_vec( dV, -mu*P/std::pow(P.norm(),3) + axyz, 1e-13, "cartesian_eom: dV = gravity + inertial acceleration" );

      // equinoctial, quaternionic and Keplerian rates vs FD of the Cartesian flow
      Equinoctial E; Keplerian KK; real_type L0, t0, M00;
      point_and_velocity_to_Equinoctial_and_Keplerian( P, V, mu, E, L0, KK, t0, M00 );
      Quaternionic Q;
      point_and_velocity_to_quaternionic( P, V, mu, Q );
      auto elems = [&]( real_type s ) {
        dvec3_t P1 = P + s*dP, V1 = V + s*dV;
        Equinoctial E1; Keplerian K1; real_type L1, t1, M1;
        point_and_velocity_to_Equinoctial_and_Keplerian( P1, V1, mu, E1, L1, K1, t1, M1 );
        Quaternionic Q1;
        point_and_velocity_to_quaternionic( P1, V1, mu, Q1 );
        Eigen::Matrix<real_type,12,1> x;
        x << E1.p, E1.f, E1.g, E1.h, E1.k, L0+std::remainder(L1-L0,2*pi),
             Q1.p, Q1.f, Q1.g, K1.a, K1.e, K1.i;
        return x;
      };
      Eigen::Matrix<real_type,12,1> fd = diff5( elems, 0.0, 1e-2 );
      real_type dEQ[6], dQ[8], dK[6];
      equinoctial_eom( E, L0, Trtn, mu, dEQ );
      quaternionic_eom( Q, Trtn, mu, dQ );
      keplerian_eom( KK, true_anomaly_to_mean_anomaly( th, K.e ), Trtn, mu, dK );
      auto close = [&]( real_type x, real_type y, real_type scale ) { return std::abs(x-y) <= 1e-6*std::abs(x) + 1e-9*scale; };
      real_type sp = std::abs(dEQ[0]);
      for ( int j = 0; j < 6; ++j )
        check( close( dEQ[j], fd(j), j == 5 ? std::abs(dEQ[5]) : (j==0 ? sp : 1e-3*sp) ),
               fmt::format( "equinoctial_eom[{}] vs FD: {:.6g} vs {:.6g}", j, dEQ[j], fd(j) ) );
      // quaternionic: p is gauge independent; f,g depend on the ideal frame (twist), so
      // the whole rate is checked through the map to the Cartesian state
      check( close( dQ[0], fd(6), sp ), fmt::format( "quaternionic_eom p vs FD: {:.6g} vs {:.6g}", dQ[0], fd(6) ) );
      auto cart = [&]( real_type s ) {
        Quaternionic Q1{ Q.p+s*dQ[0], Q.f+s*dQ[1], Q.g+s*dQ[2], Q.q0+s*dQ[3], Q.q1+s*dQ[4], Q.q2+s*dQ[5], Q.q3+s*dQ[6], Q.theta+s*dQ[7] };
        dvec3_t P1, V1;
        quaternionic_to_point_and_velocity( Q1, mu, P1, V1 );
        Eigen::Matrix<real_type,6,1> x; x << P1, V1;
        return x;
      };
      Eigen::Matrix<real_type,6,1> fc = diff5( cart, 0.0, 1e-2 );
      real_type err = std::max( ( fc.head<3>()-dP ).norm()/dP.norm(), ( fc.tail<3>()-dV ).norm()/dV.norm() );
      check( ( fc.head<3>()-dP ).norm() < 1e-6*dP.norm() && ( fc.tail<3>()-dV ).norm() < 1e-6*dV.norm(),
             fmt::format( "quaternionic_eom -> Cartesian rate: {:.3g}", err ) );
      // dq/dt . q = 0 and the rate of the quaternion is consistent with the rotation rate
      check( std::abs( Q.q0*dQ[3]+Q.q1*dQ[4]+Q.q2*dQ[5]+Q.q3*dQ[6] ) < 1e-14*std::abs(dQ[3]+dQ[4]+dQ[5]+dQ[6]+1e-30) + 1e-18, "q . dq/dt = 0" );
      for ( int j = 0; j < 3; ++j )
        check( close( dK[j], fd(9+j), j == 0 ? std::abs(dK[0]) : 1e-3*std::abs(dK[0]) ),
               fmt::format( "keplerian_eom[{}] vs FD: {:.6g} vs {:.6g}", j, dK[j], fd(9+j) ) );
    }
  }

  // ---------------------------------------------------------------------------
  // Julian dates
  // ---------------------------------------------------------------------------
  void
  test_julian() {
    check( julian_date(1957,10,4)   == 2436115.5, "JD 1957-10-04 (Sputnik)" );
    check( julian_date(2000,1,1)    == 2451544.5, "JD 2000-01-01 0h" );
    check( modified_julian_date(2000,1,1) == 51544.0, "MJD 2000-01-01" );
    check( julian_date(2000,1,1.5)  == J2000_JD, "J2000 = JD 2451545.0 at 2000-01-01 12:00" );
    check( modified_julian_date(2000,1,1.5) == J2000_MJD, "J2000 = MJD 51544.5" );
    // Meeus, Astronomical Algorithms, Chapter 7 examples
    check( julian_date(1987,1,27)   == 2446822.5, "Meeus 1987-01-27" );
    check( julian_date(1987,6,19.5) == 2446966.0, "Meeus 1987-06-19.5" );
    check( julian_date(1988,1,27)   == 2447187.5, "Meeus 1988-01-27" );
    check( julian_date(1988,6,19.5) == 2447332.0, "Meeus 1988-06-19.5" );
    check( julian_date(1900,1,1)    == 2415020.5, "Meeus 1900-01-01" );
    check( julian_date(1600,1,1)    == 2305447.5, "Meeus 1600-01-01" );
    check( julian_date(1600,12,31)  == 2305812.5, "Meeus 1600-12-31" );
    check( julian_date(1582,10,15)  == 2299160.5, "first Gregorian day" );
    check( julian_date(1970,1,1)    == 2440587.5, "Unix epoch" );
    check( modified_julian_date(1858,11,17) == 0.0, "MJD zero" );
    // leap years: 2000 yes, 1900 no
    check( julian_date(2000,3,1)-julian_date(2000,2,28) == 2.0, "2000 is leap" );
    check( julian_date(1900,3,1)-julian_date(1900,2,28) == 1.0, "1900 is not leap" );
    check( julian_date(2024,3,1)-julian_date(2024,2,28) == 2.0, "2024 is leap" );
    check( julian_date(2001,1,1)-julian_date(2000,1,1) == 366.0, "year 2000 has 366 days" );

    integer y, m, d;
    JD_to_date( 2436116.31, y, m, d );
    check( y == 1957 && m == 10 && d == 4, fmt::format( "JD_to_date 2436116.31 -> {}-{}-{}", y, m, d ) );
    MJD_to_date( 51544.0, y, m, d );
    check( y == 2000 && m == 1 && d == 1, "MJD_to_date 51544.0" );
    JD_to_date( J2000_JD, y, m, d );
    check( y == 2000 && m == 1 && d == 1, "JD_to_date(J2000)" );
    JD_to_date( 2299160.5, y, m, d );
    check( y == 1582 && m == 10 && d == 15, "JD_to_date first Gregorian day" );
    MJD_to_date( 0.0, y, m, d );
    check( y == 1858 && m == 11 && d == 17, "MJD_to_date 0" );
    JD_to_date( 2460000.5, y, m, d ); // 2023-02-25
    check( y == 2023 && m == 2 && d == 25, fmt::format( "JD_to_date 2460000.5 -> {}-{}-{}", y, m, d ) );
    // 29 February
    JD_to_date( julian_date(2000,2,29)+0.3, y, m, d );
    check( y == 2000 && m == 2 && d == 29, "2000-02-29 round trip" );

    // round trip over 1583..2200: consecutive days, valid calendar, inverse
    real_type jd = julian_date(1583,1,1);
    long      bad = 0, nonconsec = 0;
    integer   py = 1583, pm = 1, pd = 0;
    for ( long n = 0; n < 225*366; ++n, jd += 1 ) {
      JD_to_date( jd+0.3, y, m, d ); // anywhere inside the day
      if ( julian_date(y,m,d) != jd ) ++bad;
      static int const mdays[12] = {31,28,31,30,31,30,31,31,30,31,30,31};
      bool leap = (y%4==0 && y%100!=0) || y%400==0;
      int  nd   = mdays[m-1] + ((m==2 && leap)?1:0);
      if ( m < 1 || m > 12 || d < 1 || d > nd ) ++bad;
      // consecutive: previous date + 1 day
      bool next = ( y == py && m == pm && d == pd+1 ) ||
                  ( y == py && m == pm+1 && d == 1 )  ||
                  ( y == py+1 && m == 1 && d == 1 && pm == 12 && pd == 31 );
      if ( n > 0 && !next ) ++nonconsec;
      py = y; pm = m; pd = d;
    }
    check( bad == 0,       fmt::format( "{} date round trip failures", bad ) );
    check( nonconsec == 0, fmt::format( "{} non consecutive dates", nonconsec ) );
  }

  // ---------------------------------------------------------------------------
  // Sun direction
  // ---------------------------------------------------------------------------
  void
  test_sun() {
    // epoch: J2000, time unit = 1 day
    SunAnalytic sun( 0.0, 86400.0 );
    check( sun.epoch_days() == 0.0 && sun.time_unit() == 86400.0, "accessors" );
    real_type const eps = 23.439*deg;
    // equinoxes and solstices of 2000 (UT, Astronomical Almanac), d from J2000
    struct Ev { char const * name; real_type JD; dvec3_t s; };
    std::vector<Ev> evs = {
      { "March equinox",     julian_date(2000, 3,20) + (7.0+35.0/60)/24,  dvec3_t( 1, 0, 0) },
      { "June solstice",     julian_date(2000, 6,21) + (1.0+48.0/60)/24,  dvec3_t( 0, std::cos(eps), std::sin(eps)) },
      { "September equinox", julian_date(2000, 9,22) + (17.0+27.0/60)/24, dvec3_t(-1, 0, 0) },
      { "December solstice", julian_date(2000,12,21) + (13.0+37.0/60)/24, dvec3_t( 0,-std::cos(eps),-std::sin(eps)) },
    };
    for ( Ev const & ev : evs ) {
      dvec3_t s = sun.direction( ev.JD - J2000_JD );
      real_type ang = std::acos( std::min( 1.0, s.dot(ev.s) ) );
      check( ang < 0.012*deg, fmt::format( "{}: {:.4f} deg from the expected direction", ev.name, ang/deg ) );
    }
    // epoch + time unit equivalence
    SunAnalytic sunb( 1000.0, 3600.0 ); // t in hours
    for ( real_type t : { -3000.0, 0.0, 12.5, 45000.0 } ) {
      dvec3_t a = sunb.direction( t );
      dvec3_t b = SunAnalytic( 0.0, 86400.0 ).direction( 1000.0 + t/24 );
      check_vec( a, b, 1e-13, "epoch/time unit conversion" );
      check_close( a.norm(), 1.0, 1e-15, "|s| = 1" );
      dvec3_t r = sunb.rate( t );
      check_vec( r, SunAnalytic( 0.0, 86400.0 ).rate( 1000.0 + t/24 )/24, 1e-13, "rate scales with the time unit" );
    }
    // unit norm, rate vs finite differences, rate orthogonal to s, |rate| ~ 0.986 deg/day
    Rand Rnd(11);
    for ( int n = 0; n < 200; ++n ) {
      real_type t = Rnd(-18000,18000);
      dvec3_t s = sun.direction( t );
      dvec3_t r = sun.rate( t );
      check_close( s.norm(), 1.0, 1e-15, "|s| = 1" );
      dvec3_t fd = diff5( [&]( real_type x ) { return sun.direction(x); }, t, 1e-2 );
      check( (r-fd).norm() < 1e-10, fmt::format( "rate vs FD: {:.3g}", (r-fd).norm() ) );
      check( std::abs( s.dot(r) ) < 1e-15, "s . ds/dt = 0" );
      check( r.norm() > 0.95*deg && r.norm() < 1.02*deg, fmt::format( "|ds/dt| = {:.4f} deg/day", r.norm()/deg ) );
    }
    // the Sun stays within the ecliptic band: |s_z| <= sin(eps)
    for ( int n = 0; n < 100; ++n )
      check( std::abs( sun.direction( Rnd(-9000,9000) ).z() ) <= std::sin(23.5*deg), "|s_z| <= sin(obliquity)" );
  }

  // ---------------------------------------------------------------------------
  // dipole
  // ---------------------------------------------------------------------------
  void
  test_dipole() {
    real_type const m = EarthMagneticMoment_Tm3;
    Rand Rnd(77);
    for ( int n = 0; n < 50; ++n ) {
      dvec3_t P = Rnd(0.4,3.0)*radiusEarth_km*dvec3_t( Rnd(-1,1), Rnd(-1,1), Rnd(-1,1) ).normalized();
      dvec3_t B = earth_magnetic_field_dipole( P );
      real_type r = P.norm();
      dvec3_t   rh = P/r, mm( 0, 0, m );
      check_vec( B, (3*rh*mm.dot(rh) - mm)/(r*r*r), 1e-14, "dipole formula" );
      // scaling B(2r) = B(r)/8
      check_vec( earth_magnetic_field_dipole( 2*P ), B/8, 1e-14, "B ~ r^-3" );
      // |B| = m/r^3 sqrt(1+3 sin^2(lat))
      real_type s = P.z()/r;
      check_close( B.norm(), m/(r*r*r)*std::sqrt( 1+3*s*s ), 1e-13, "|B|" );
      // divergence = 0 (central differences)
      real_type h = 1e-3*r, div = 0;
      for ( int c = 0; c < 3; ++c ) {
        dvec3_t d = dvec3_t::Zero(); d(c) = h;
        dvec3_t Bp = earth_magnetic_field_dipole( P+d ), Bm = earth_magnetic_field_dipole( P-d );
        dvec3_t Bp2 = earth_magnetic_field_dipole( P+2*d ), Bm2 = earth_magnetic_field_dipole( P-2*d );
        div += ( (Bm2(c)-Bp2(c)) + 8*(Bp(c)-Bm(c)) )/(12*h);
      }
      check( std::abs(div) < 1e-8*B.norm()/r, fmt::format( "div B = {:.3g} (|B|/r = {:.3g})", div, B.norm()/r ) );
    }
    // equator and pole of the Earth surface (nT)
    dvec3_t Be = earth_magnetic_field_dipole( dvec3_t( radiusEarth_km, 0, 0 ) );
    dvec3_t Bp = earth_magnetic_field_dipole( dvec3_t( 0, 0, radiusEarth_km ) );
    real_type B0 = m/(radiusEarth_km*radiusEarth_km*radiusEarth_km);
    check_close( B0, 3.07e4, 3e-3, "equatorial field ~ 30700 nT" );
    check_vec( Be, dvec3_t( 0, 0, -B0 ), 1e-14, "equator: -B0 z" );
    check_vec( Bp, dvec3_t( 0, 0, 2*B0 ), 1e-14, "pole: +2 B0 z" );
    check( earth_magnetic_field_dipole( dvec3_t::Zero() ).norm() == 0, "r = 0 returns zero" );
  }

  // ---------------------------------------------------------------------------
  // sanity checks
  // ---------------------------------------------------------------------------
  void
  test_sanity() {
    real_type const nan = std::numeric_limits<real_type>::quiet_NaN();
    real_type const inf = std::numeric_limits<real_type>::infinity();
    // Keplerian
    Keplerian K{ 1.0, 0.1, 0.5, 1.0, 2.0 };
    check( K.sanity_check(), "Keplerian valid" );
    check( K.sanity_check(true), "Keplerian valid (allow hyperbolic)" );
    { Keplerian B = K; B.a = 0;     check( !B.sanity_check(), "a = 0" ); }
    { Keplerian B = K; B.a = -1;    check( !B.sanity_check(), "a < 0" ); }
    { Keplerian B = K; B.e = -0.1;  check( !B.sanity_check(), "e < 0" ); }
    { Keplerian B = K; B.e = 1.0;   check( !B.sanity_check(), "e = 1" ); }
    { Keplerian B = K; B.e = 1.5;   check( !B.sanity_check(), "e > 1 with a > 0" ); }
    { Keplerian B = K; B.a = nan;   check( !B.sanity_check(), "a nan" ); }
    { Keplerian B = K; B.a = inf;   check( !B.sanity_check(), "a inf" ); }
    { Keplerian B = K; B.e = nan;   check( !B.sanity_check(), "e nan" ); }
    { Keplerian B = K; B.i = nan;   check( !B.sanity_check(), "i nan" ); }
    { Keplerian B = K; B.Omega = inf; check( !B.sanity_check(), "Omega inf" ); }
    { Keplerian B = K; B.omega = nan; check( !B.sanity_check(), "omega nan" ); }
    { Keplerian H{ -2.0, 1.5, 0.3, 0.0, 0.0 };
      check( !H.sanity_check(), "hyperbolic rejected by default" );
      check( H.sanity_check(true), "hyperbolic accepted on request" );
      Keplerian H2 = H; H2.a = 2.0; check( !H2.sanity_check(true), "a>0, e>1 rejected" );
      H2 = H; H2.e = 0.5; check( !H2.sanity_check(true), "a<0, e<1 rejected" ); }
    // Keplerian singular
    check( K.is_nonsingular() && !K.is_singular(), "generic Keplerian is nonsingular" );
    { Keplerian B = K; B.i = 0;      check( B.is_singular(), "i = 0 singular" ); }
    { Keplerian B = K; B.i = pi;     check( B.is_singular(), "i = pi singular" ); }
    { Keplerian B = K; B.i = 1e-9;   check( B.is_singular(), "i = 1e-9 singular" ); }
    { Keplerian B = K; B.i = 1e-6;   check( !B.is_singular(), "i = 1e-6 not singular with default tol" ); }
    { Keplerian B = K; B.i = 1e-6;   check( B.is_singular(1e-5), "i = 1e-6 singular with tol 1e-5" ); }
    { Keplerian B = K; B.e = 0;      check( B.is_singular(), "e = 0 singular" ); }
    { Keplerian B = K; B.e = 1e-9;   check( B.is_singular(), "e = 1e-9 singular" ); }
    { Keplerian B = K; B.e = 1;      check( B.is_singular(), "e = 1 singular" ); }
    { Keplerian B = K; B.e = 1-1e-9; check( B.is_singular(), "e = 1-1e-9 singular" ); }
    { Keplerian B = K; B.i = pi/2;   check( B.is_nonsingular(), "polar nonsingular" ); }

    // Equinoctial
    Equinoctial E{ 1.0, 0.1, 0.2, 0.3, 0.4, false };
    check( E.sanity_check(), "Equinoctial valid" );
    { Equinoctial B = E; B.p = 0;     check( !B.sanity_check(), "p = 0" ); }
    { Equinoctial B = E; B.p = -1;    check( !B.sanity_check(), "p < 0" ); }
    { Equinoctial B = E; B.p = nan;   check( !B.sanity_check(), "p nan" ); }
    { Equinoctial B = E; B.f = 0.8; B.g = 0.6; check( !B.sanity_check(), "f^2+g^2 = 1" ); }
    { Equinoctial B = E; B.f = 0.8; B.g = 0.7; check( !B.sanity_check(), "f^2+g^2 > 1" ); }
    { Equinoctial B = E; B.f = 0.8; B.g = 0.59; check( B.sanity_check(), "f^2+g^2 < 1" ); }
    { Equinoctial B = E; B.f = nan;   check( !B.sanity_check(), "f nan" ); }
    { Equinoctial B = E; B.g = inf;   check( !B.sanity_check(), "g inf" ); }
    { Equinoctial B = E; B.h = nan;   check( !B.sanity_check(), "h nan" ); }
    { Equinoctial B = E; B.k = inf;   check( !B.sanity_check(), "k inf" ); }
    // singular: prograde i = pi (h,k -> infinity), retrograde i = 0
    check( E.is_nonsingular(), "prograde generic nonsingular" );
    { Equinoctial B = E; B.h = 1e12; B.k = 0; check( B.is_singular(), "prograde, i -> pi singular" ); }
    { Equinoctial B = E; B.h = 0; B.k = 0;    check( B.is_nonsingular(), "prograde i = 0 is regular" ); }
    { Equinoctial B = E; B.retrograde = true; B.h = 0; B.k = 0; check( B.is_nonsingular(), "retrograde i = pi is regular" ); }
    { Equinoctial B = E; B.retrograde = true; B.h = 1e12; B.k = 0; check( B.is_singular(), "retrograde, i -> 0 singular" ); }
    { Equinoctial B = E; B.retrograde = true; B.h = 1e3; B.k = 0; check( B.is_nonsingular(1e-6) && B.is_singular(1e-2), "tolerance" ); }
    // conversions produce valid elements
    for ( Keplerian const & KK : sample_keplerian(false,20) ) {
      Equinoctial EQ;
      from_Keplerian_to_Equinoctial( KK, EQ );
      check( KK.sanity_check(), "sample Keplerian valid" );
      check( EQ.sanity_check(), "converted Equinoctial valid" );
      check( EQ.is_nonsingular(), "converted Equinoctial nonsingular" );
    }

    // Quaternionic
    Quaternionic Q;
    { dvec3_t P, V;
      Keplerian_to_point_and_velocity( K, 0.4, muS, P, V );
      point_and_velocity_to_quaternionic( P, V, muS, Q );
      check( Q.sanity_check(), "Quaternionic from Cartesian valid" ); }
    { Quaternionic B = Q; B.p = 0;      check( !B.sanity_check(), "Q p = 0" ); }
    { Quaternionic B = Q; B.p = -1e-3;  check( !B.sanity_check(), "Q p < 0" ); }
    { Quaternionic B = Q; B.p = nan;    check( !B.sanity_check(), "Q p nan" ); }
    { Quaternionic B = Q; B.f = 0.6; B.g = 0.8; check( !B.sanity_check(), "Q f^2+g^2 = 1" ); }
    { Quaternionic B = Q; B.f = 0.7; B.g = 0.8; check( !B.sanity_check(), "Q f^2+g^2 > 1" ); }
    { Quaternionic B = Q; B.f = nan;    check( !B.sanity_check(), "Q f nan" ); }
    { Quaternionic B = Q; B.g = inf;    check( !B.sanity_check(), "Q g inf" ); }
    { Quaternionic B = Q; B.theta = nan; check( !B.sanity_check(), "Q theta nan" ); }
    { Quaternionic B = Q; B.q0 *= 1.001; check( !B.sanity_check(), "Q non unit quaternion" ); }
    { Quaternionic B = Q; B.q0 *= 1.001; check( B.sanity_check(1e-2), "Q tolerance" ); }
    { Quaternionic B = Q; B.q3 = nan;   check( !B.sanity_check(), "Q q3 nan" ); }
    { Quaternionic B = Q; B.q1 = inf;   check( !B.sanity_check(), "Q q1 inf" ); }
    { Quaternionic B = Q; B.q0 = B.q1 = B.q2 = B.q3 = 0; check( !B.sanity_check(), "Q zero quaternion" ); }
    // all the sample states converted to Quaternionic are valid (also i = 0, pi)
    for ( Keplerian KK : { Keplerian{1,0.2,0,0,0.5}, Keplerian{1,0.2,pi,0,0.5}, Keplerian{1.2,0,0.7,0.4,0}, Keplerian{2,0.98,0.5,1,2} } ) {
      dvec3_t P, V;
      Keplerian_to_point_and_velocity( KK, 1.1, muS, P, V );
      Quaternionic QQ;
      point_and_velocity_to_quaternionic( P, V, muS, QQ );
      check( QQ.sanity_check(), "Quaternionic valid for singular Keplerian elements" );
    }
  }

  // ---------------------------------------------------------------------------
  void
  test_eccentricity_vector() {
    for ( Keplerian const & K : sample_keplerian(false,30) ) {
      Equinoctial EQ;
      real_type   L;
      from_Keplerian_to_Equinoctial( K, 0.9, EQ, L );
      real_type P[3], V[3];
      equinoctial_to_point_and_velocity( EQ, L, muS, P, V );
      dvec3_t   p( P[0], P[1], P[2] ), v( V[0], V[1], V[2] );
      dvec3_t   ev = eccentricity_vector( p, v, muS );
      real_type A[3];
      equinoctial_to_invariant_Avec( EQ, muS, A );
      check_vec( ev, dvec3_t( A[0], A[1], A[2] )/muS, 1e-11, "e = A/mu (equinoctial invariant)" );
      check_close( ev.norm(), K.e, 1e-11, "|e| = e" );
      // points to the periapsis: P(theta=0) direction
      dvec3_t pp, vp;
      Keplerian_to_point_and_velocity( K, 0.0, muS, pp, vp );
      if ( K.e > 1e-3 ) check_vec( ev/ev.norm(), pp.normalized(), 1e-10, "e points to the periapsis" );
      // orthogonal to the angular momentum
      check( std::abs( ev.dot( p.cross(v).normalized() ) ) < 1e-11, "e . h = 0" );
    }
    // circular orbit: zero vector; mu scaling
    dvec3_t p(1,0,0), v(0,std::sqrt(muS),0);
    check( eccentricity_vector( p, v, muS ).norm() < 1e-14, "circular: e = 0" );
    check_close( eccentricity_vector( p, 2*v, muS ).norm(), 3.0, 1e-14, "|e| = 3 for v = 2 v_circ" );
  }

}

int
main() {
  guarded( "constants, units, J2000 elements",     []{ test_constants(); } );
  guarded( "J2 = gradient of its potential",       []{ test_j2_gradient(); } );
  guarded( "J2 in the RTN frame",                  []{ test_j2_rtn(); } );
  guarded( "drag",                                 []{ test_drag(); } );
  guarded( "environment -> equations of motion",   []{ test_environment_in_eom(); } );
  guarded( "Julian dates",                         []{ test_julian(); } );
  guarded( "SunAnalytic",                          []{ test_sun(); } );
  guarded( "Earth magnetic dipole",                []{ test_dipole(); } );
  guarded( "sanity checks and singularities",      []{ test_sanity(); } );
  guarded( "eccentricity_vector",                  []{ test_eccentricity_vector(); } );
  return report( "test_environment" );
}

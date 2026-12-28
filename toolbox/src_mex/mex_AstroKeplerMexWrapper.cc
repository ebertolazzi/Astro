/****************************************************************************\
  Copyright (c) Enrico Bertolazzi 2016-2026
  All Rights Reserved.

  This program is distributed in the hope that it will be useful,
  but WITHOUT ANY WARRANTY; without even the implied warranty of
  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.
  See the file license.txt for more details.
\****************************************************************************/

//
// file: mex_AstroKeplerMexWrapper.cc
//
// MEX wrapper of the free functions of include/Astro/Kepler.hxx
// (see lib/AstroKepler.m):   res = AstroKeplerMexWrapper( 'command', ... )
//
// The Equinoctial and Keplerian elements are MATLAB structs with the fields
// of the C++ structs; the fields can be scalars or vectors (the functions are
// then evaluated item by item, a scalar is repeated).  3-vectors are 3 x N.
//

#include "AstroMex.hh"

namespace AstroMex {

  // (EQ) -> array
  template <typename F> static void eq1( Ctx const & c, F && f )
  {
    c.need( 1, 1 );
    EQArr E = EQArr::read( c.arg( 0 ) );
    Arr   R = make_out( 1, E.list() );
    for ( size_t j = 0; j < R.N; ++j ) R.at( 0, j ) = f( E.at( j ) );
    c.out( 0, R );
  }

  // (EQ,L) -> array
  template <typename F> static void eq_L( Ctx const & c, F && f )
  {
    c.need( 2, 2 );
    EQArr E = EQArr::read( c.arg( 0 ) );
    Arr   L = c.arr( 1 );
    Arr   R = make_out( 1, E.list( { &L } ) );
    for ( size_t j = 0; j < R.N; ++j ) R.at( 0, j ) = f( E.at( j ), L( 0, j ) );
    c.out( 0, R );
  }

  // (EQ,L,muS) -> array
  template <typename F> static void eq_L_mu( Ctx const & c, F && f )
  {
    c.need( 3, 3 );
    EQArr E  = EQArr::read( c.arg( 0 ) );
    Arr   L  = c.arr( 1 );
    Arr   mu = c.arr( 2 );
    Arr   R  = make_out( 1, E.list( { &L, &mu } ) );
    for ( size_t j = 0; j < R.N; ++j ) R.at( 0, j ) = f( E.at( j ), L( 0, j ), mu( 0, j ) );
    c.out( 0, R );
  }

  static Arr rtn_out( size_t N ) { return Arr( 3, N ); }

  // (P,V) -> three 3 x N arrays  (f fills Dr, Dt, Dn)
  static void rtn_from_PV( Ctx const & c )
  {
    c.need( 2, 2 );
    Arr P = c.arr( 0, 3 ), V = c.arr( 1, 3 );
    size_t N = bcast( { &P, &V } );
    Arr Dr = rtn_out( N ), Dt = rtn_out( N ), Dn = rtn_out( N );
    for ( size_t j = 0; j < N; ++j ) {
      dvec3_t r, t, n;
      point_and_velocity_to_Frenet_RTN( vec3( P, j ), vec3( V, j ), r, t, n );
      put3( Dr, j, r );
      put3( Dt, j, t );
      put3( Dn, j, n );
    }
    c.out( 0, Dr );
    c.out( 1, Dt );
    c.out( 2, Dn );
  }

  // (EQ,L,Trtn) -> 3 x N   or   (P,V,T) -> 3 x N
  template <typename F> static void eq_L_T( Ctx const & c, F && f )
  {
    c.need( 3, 3 );
    EQArr E = EQArr::read( c.arg( 0 ) );
    Arr   L = c.arr( 1 );
    Arr   T = c.arr( 2, 3 );
    Arr   R = make_out( 3, E.list( { &L, &T } ) );
    for ( size_t j = 0; j < R.N; ++j ) {
      dvec3_t out;
      f( E.at( j ), L( 0, j ), vec3( T, j ), out );
      put3( R, j, out );
    }
    c.out( 0, R );
  }

  template <typename F> static void pv_T( Ctx const & c, F && f )
  {
    c.need( 3, 3 );
    Arr P = c.arr( 0, 3 ), V = c.arr( 1, 3 ), T = c.arr( 2, 3 );
    Arr R = make_out( 3, { &P, &V, &T } );
    for ( size_t j = 0; j < R.N; ++j ) {
      dvec3_t out;
      f( vec3( P, j ), vec3( V, j ), vec3( T, j ), out );
      put3( R, j, out );
    }
    c.out( 0, R );
  }

#define K_MAP2( NAME, FUN ) { NAME, S( []( Ctx & c ) { map2( c, []( double x, double e ) { return AstroLib::FUN( x, e ); } ); } ) }
#define K_EQ1( NAME, FUN ) { NAME, S( []( Ctx & c ) { eq1( c, []( Equinoctial const & E ) { return AstroLib::FUN( E ); } ); } ) }
#define K_EQ_L( NAME, FUN ) { NAME, S( []( Ctx & c ) { eq_L( c, []( Equinoctial const & E, double L ) { return AstroLib::FUN( E, L ); } ); } ) }
#define K_EQ_L_MU( NAME, FUN ) \
  { NAME, S( []( Ctx & c ) { eq_L_mu( c, []( Equinoctial const & E, double L, double mu ) { return AstroLib::FUN( E, L, mu ); } ); } ) }

  static Table const & table()
  {
    static Table const T = {
      // ---- anomalies -------------------------------------------------------
      K_MAP2( "mean_anomaly_to_E", mean_anomaly_to_E ),
      K_MAP2( "mean_anomaly_to_H", mean_anomaly_to_H ),
      K_MAP2( "eccentric_anomaly_to_true_anomaly", eccentric_anomaly_to_true_anomaly ),
      K_MAP2( "E_to_true_anomaly", E_to_true_anomaly ),
      K_MAP2( "H_to_true_anomaly", H_to_true_anomaly ),
      K_MAP2( "true_anomaly_to_mean_anomaly", true_anomaly_to_mean_anomaly ),
      K_MAP2( "true_anomaly_to_eccentric_anomaly", true_anomaly_to_eccentric_anomaly ),
      K_MAP2( "eccentric_anomaly_to_mean_anomaly", eccentric_anomaly_to_mean_anomaly ),
      K_MAP2( "true_anomaly_to_H", true_anomaly_to_H ),
      K_MAP2( "H_to_mean_anomaly", H_to_mean_anomaly ),
      K_MAP2( "mean_anomaly_to_true_anomaly", mean_anomaly_to_true_anomaly ),
      K_EQ_L( "true_longitude_to_mean_longitude", true_longitude_to_mean_longitude ),
      K_EQ_L( "mean_longitude_to_true_longitude", mean_longitude_to_true_longitude ),

      // ---- scalar functions of the equinoctial elements ---------------------
      K_EQ1( "equinoctial_to_invariant_A", equinoctial_to_invariant_A ),
      K_EQ1( "equinoctial_to_invariant_E", equinoctial_to_invariant_E ),
      K_EQ1( "equinoctial_to_invariant_I", equinoctial_to_invariant_I ),
      K_EQ1( "equinoctial_to_invariant_lowercase_omega", equinoctial_to_invariant_lowercase_omega ),
      K_EQ1( "equinoctial_to_invariant_uppercase_Omega", equinoctial_to_invariant_uppercase_Omega ),
      K_EQ1( "equinoctial_to_apoapsis", equinoctial_to_apoapsis ),
      K_EQ1( "equinoctial_to_periapsis", equinoctial_to_periapsis ),
      { "equinoctial_to_orbit_energy", S( []( Ctx & c ) {
          c.need( 2, 2 );
          EQArr E  = EQArr::read( c.arg( 0 ) );
          Arr   mu = c.arr( 1 );
          Arr   R  = make_out( 1, E.list( { &mu } ) );
          for ( size_t j = 0; j < R.N; ++j ) R.at( 0, j ) = equinoctial_to_orbit_energy( E.at( j ), mu( 0, j ) );
          c.out( 0, R );
        } ) },
      K_EQ_L( "equinoctial_to_x", equinoctial_to_x ),
      K_EQ_L( "equinoctial_to_y", equinoctial_to_y ),
      K_EQ_L( "equinoctial_to_z", equinoctial_to_z ),
      K_EQ_L( "equinoctial_to_radius", equinoctial_to_radius ),
      K_EQ_L_MU( "equinoctial_to_vx", equinoctial_to_vx ),
      K_EQ_L_MU( "equinoctial_to_vy", equinoctial_to_vy ),
      K_EQ_L_MU( "equinoctial_to_vz", equinoctial_to_vz ),
      // |v| (C++: the overload of equinoctial_to_velocity returning a real)
      { "equinoctial_to_speed", S( []( Ctx & c ) {
          eq_L_mu( c, []( Equinoctial const & E, double L, double mu ) { return AstroLib::equinoctial_to_velocity( E, L, mu ); } );
        } ) },

      // ---- invariants as vectors -------------------------------------------
      { "equinoctial_to_invariant_Lvec", S( []( Ctx & c ) {
          c.need( 2, 2 );
          EQArr E = EQArr::read( c.arg( 0 ) );
          Arr   mu = c.arr( 1 );
          Arr   R  = make_out( 3, E.list( { &mu } ) );
          for ( size_t j = 0; j < R.N; ++j ) equinoctial_to_invariant_Lvec( E.at( j ), mu( 0, j ), R.col( j ) );
          c.out( 0, R );
        } ) },
      { "equinoctial_to_invariant_Avec", S( []( Ctx & c ) {
          c.need( 2, 2 );
          EQArr E  = EQArr::read( c.arg( 0 ) );
          Arr   mu = c.arr( 1 );
          Arr   R  = make_out( 3, E.list( { &mu } ) );
          for ( size_t j = 0; j < R.N; ++j ) equinoctial_to_invariant_Avec( E.at( j ), mu( 0, j ), R.col( j ) );
          c.out( 0, R );
        } ) },
      // EQ = invariant_to_equinoctial(L,A,muS,retrograde)
      { "invariant_to_equinoctial", S( []( Ctx & c ) {
          c.need( 4, 4 );
          Arr L = c.arr( 0, 3 ), A = c.arr( 1, 3 ), mu = c.arr( 2 ), r = c.arr( 3 );
          Arr shape = make_out( 1, { &L, &A, &mu, &r } );
          EQOut o( shape );
          for ( size_t j = 0; j < shape.N; ++j ) {
            Equinoctial E{};
            invariant_to_equinoctial( &L.v[3 * ( L.N == 1 ? 0 : j )], &A.v[3 * ( A.N == 1 ? 0 : j )], mu( 0, j ), r( 0, j ) != 0, E );
            o.set( j, E );
          }
          c.out( 0, o.to_mx() );
        } ) },

      // ---- Cartesian state from the equinoctial elements -------------------
      { "equinoctial_to_point", S( []( Ctx & c ) {
          c.need( 2, 2 );
          EQArr E = EQArr::read( c.arg( 0 ) );
          Arr   L = c.arr( 1 );
          Arr   R = make_out( 3, E.list( { &L } ) );
          for ( size_t j = 0; j < R.N; ++j ) equinoctial_to_point( E.at( j ), L( 0, j ), R.col( j ) );
          c.out( 0, R );
        } ) },
      { "equinoctial_to_velocity", S( []( Ctx & c ) {
          c.need( 3, 3 );
          EQArr E  = EQArr::read( c.arg( 0 ) );
          Arr   L  = c.arr( 1 );
          Arr   mu = c.arr( 2 );
          Arr   R  = make_out( 3, E.list( { &L, &mu } ) );
          for ( size_t j = 0; j < R.N; ++j ) equinoctial_to_velocity( E.at( j ), L( 0, j ), mu( 0, j ), R.col( j ) );
          c.out( 0, R );
        } ) },
      { "equinoctial_to_point_and_velocity", S( []( Ctx & c ) {
          c.need( 3, 3 );
          EQArr E  = EQArr::read( c.arg( 0 ) );
          Arr   L  = c.arr( 1 );
          Arr   mu = c.arr( 2 );
          Arr   P  = make_out( 3, E.list( { &L, &mu } ) );
          Arr   V  = Arr( 3, P.N );
          for ( size_t j = 0; j < P.N; ++j ) equinoctial_to_point_and_velocity( E.at( j ), L( 0, j ), mu( 0, j ), P.col( j ), V.col( j ) );
          c.out( 0, P );
          c.out( 1, V );
        } ) },
      { "eccentricity_vector", S( []( Ctx & c ) {
          c.need( 3, 3 );
          Arr P = c.arr( 0, 3 ), V = c.arr( 1, 3 ), mu = c.arr( 2 );
          Arr R = make_out( 3, { &P, &V, &mu } );
          for ( size_t j = 0; j < R.N; ++j ) put3( R, j, eccentricity_vector( vec3( P, j ), vec3( V, j ), mu( 0, j ) ) );
          c.out( 0, R );
        } ) },
      // [EQ,L,K,theta,M0] = point_and_velocity_to_Equinoctial_and_Keplerian(P,V,muS)
      { "point_and_velocity_to_Equinoctial_and_Keplerian", S( []( Ctx & c ) {
          c.need( 3, 3 );
          Arr P = c.arr( 0, 3 ), V = c.arr( 1, 3 ), mu = c.arr( 2 );
          size_t N = bcast( { &P, &V, &mu } );
          Arr one( 1, N );
          EQOut eo( one );
          KOut  ko( one );
          Arr   L( 1, N ), theta( 1, N ), M0( 1, N );
          for ( size_t j = 0; j < N; ++j ) {
            Equinoctial E{};
            Keplerian   K{};
            real_type   l, th, m0;
            point_and_velocity_to_Equinoctial_and_Keplerian( vec3( P, j ), vec3( V, j ), mu( 0, j ), E, l, K, th, m0 );
            eo.set( j, E );
            ko.set( j, K );
            L.at( 0, j )     = l;
            theta.at( 0, j ) = th;
            M0.at( 0, j )    = m0;
          }
          c.out( 0, eo.to_mx() );
          c.out( 1, L );
          c.out( 2, ko.to_mx() );
          c.out( 3, theta );
          c.out( 4, M0 );
        } ) },
      // [P,V] = Keplerian_to_point_and_velocity(K,theta,muS)
      { "Keplerian_to_point_and_velocity", S( []( Ctx & c ) {
          c.need( 3, 3 );
          KArr K = KArr::read( c.arg( 0 ) );
          Arr  th = c.arr( 1 ), mu = c.arr( 2 );
          Arr  P = make_out( 3, K.list( { &th, &mu } ) );
          Arr  V( 3, P.N );
          for ( size_t j = 0; j < P.N; ++j ) {
            dvec3_t p, v;
            Keplerian_to_point_and_velocity( K.at( j ), th( 0, j ), mu( 0, j ), p, v );
            put3( P, j, p );
            put3( V, j, v );
          }
          c.out( 0, P );
          c.out( 1, V );
        } ) },

      // ---- Keplerian <-> equinoctial ----------------------------------------
      // EQ = from_Keplerian_to_Equinoctial(K)   [EQ,L] = from_Keplerian_to_Equinoctial(K,theta)
      { "from_Keplerian_to_Equinoctial", S( []( Ctx & c ) {
          c.need( 1, 2 );
          KArr K  = KArr::read( c.arg( 0 ) );
          bool wt = c.nargs() == 2;
          Arr  th = wt ? c.arr( 1 ) : Arr();
          Arr  shape = make_out( 1, K.list( wt ? std::vector<Arr const *>{ &th } : std::vector<Arr const *>{} ) );
          EQOut eo( shape );
          Arr   L = Arr::like( shape );
          for ( size_t j = 0; j < shape.N; ++j ) {
            Equinoctial E{};
            if ( wt ) {
              real_type l;
              from_Keplerian_to_Equinoctial( K.at( j ), th( 0, j ), E, l );
              L.at( 0, j ) = l;
            }
            else
              from_Keplerian_to_Equinoctial( K.at( j ), E );
            eo.set( j, E );
          }
          c.out( 0, eo.to_mx() );
          if ( wt ) c.out( 1, L );
        } ) },
      // K = from_equinoctial_to_Keplerian(EQ)   [K,theta] = from_equinoctial_to_Keplerian(EQ,L)
      { "from_equinoctial_to_Keplerian", S( []( Ctx & c ) {
          c.need( 1, 2 );
          EQArr E  = EQArr::read( c.arg( 0 ) );
          bool  wl = c.nargs() == 2;
          Arr   L  = wl ? c.arr( 1 ) : Arr();
          Arr   shape = make_out( 1, E.list( wl ? std::vector<Arr const *>{ &L } : std::vector<Arr const *>{} ) );
          KOut  ko( shape );
          Arr   theta = Arr::like( shape );
          for ( size_t j = 0; j < shape.N; ++j ) {
            Keplerian K{};
            if ( wl ) {
              real_type th;
              from_equinoctial_to_Keplerian( E.at( j ), L( 0, j ), K, th );
              theta.at( 0, j ) = th;
            }
            else
              from_equinoctial_to_Keplerian( E.at( j ), K );
            ko.set( j, K );
          }
          c.out( 0, ko.to_mx() );
          if ( wl ) c.out( 1, theta );
        } ) },
      // [f,g,w] = equinoctial_to_reference(EQ)
      { "equinoctial_to_reference", S( []( Ctx & c ) {
          c.need( 1, 1 );
          EQArr E = EQArr::read( c.arg( 0 ) );
          Arr   shape = make_out( 1, E.list() );
          Arr   f( 3, shape.N ), g( 3, shape.N ), w( 3, shape.N );
          for ( size_t j = 0; j < shape.N; ++j ) equinoctial_to_reference( E.at( j ), f.col( j ), g.col( j ), w.col( j ) );
          c.out( 0, f );
          c.out( 1, g );
          c.out( 2, w );
        } ) },
      // [X,Y,Z] = Keplerian_to_reference(K)
      { "Keplerian_to_reference", S( []( Ctx & c ) {
          c.need( 1, 1 );
          KArr K = KArr::read( c.arg( 0 ) );
          Arr  shape = make_out( 1, K.list() );
          Arr  X( 3, shape.N ), Y( 3, shape.N ), Z( 3, shape.N );
          for ( size_t j = 0; j < shape.N; ++j ) Keplerian_to_reference( K.at( j ), X.col( j ), Y.col( j ), Z.col( j ) );
          c.out( 0, X );
          c.out( 1, Y );
          c.out( 2, Z );
        } ) },

      // ---- RTN frames and transforms ---------------------------------------
      { "point_and_velocity_to_Frenet_RTN", S( []( Ctx & c ) { rtn_from_PV( c ); } ) },
      { "equinoctial_to_Frenet_RTN", S( []( Ctx & c ) {
          c.need( 2, 2 );
          EQArr E = EQArr::read( c.arg( 0 ) );
          Arr   L = c.arr( 1 );
          Arr   shape = make_out( 1, E.list( { &L } ) );
          Arr   Dr( 3, shape.N ), Dt( 3, shape.N ), Dn( 3, shape.N );
          for ( size_t j = 0; j < shape.N; ++j ) {
            dvec3_t r, t, n;
            equinoctial_to_Frenet_RTN( E.at( j ), L( 0, j ), r, t, n );
            put3( Dr, j, r );
            put3( Dt, j, t );
            put3( Dn, j, n );
          }
          c.out( 0, Dr );
          c.out( 1, Dt );
          c.out( 2, Dn );
        } ) },
      // R = equinoctial_to_RTN_matrix(EQ,L): 3 x 3 (x N), the columns are the vectors (R,T,N)
      { "equinoctial_to_RTN_matrix", S( []( Ctx & c ) {
          c.need( 2, 2 );
          EQArr E = EQArr::read( c.arg( 0 ) );
          Arr   L = c.arr( 1 );
          Arr   R = make_out( 9, E.list( { &L } ) );
          for ( size_t j = 0; j < R.N; ++j ) {
            Eigen::Matrix<real_type, 3, 3> M = equinoctial_to_RTN_matrix( E.at( j ), L( 0, j ) );
            for ( size_t r = 0; r < 3; ++r )
              for ( size_t k = 0; k < 3; ++k ) R.at( r + 3 * k, j ) = M( static_cast<Eigen::Index>( r ), static_cast<Eigen::Index>( k ) );
          }
          c.out( 0, R.to_mx_3x3() );
        } ) },
      { "equinoctial_Trtn_to_Txyz", S( []( Ctx & c ) {
          eq_L_T( c, []( Equinoctial const & E, double L, dvec3_t const & T, dvec3_t & O ) { equinoctial_Trtn_to_Txyz( E, L, T, O ); } );
        } ) },
      { "equinoctial_Txyz_to_Trtn", S( []( Ctx & c ) {
          eq_L_T( c, []( Equinoctial const & E, double L, dvec3_t const & T, dvec3_t & O ) { equinoctial_Txyz_to_Trtn( E, L, T, O ); } );
        } ) },
      { "point_and_velocity_Trtn_to_Txyz", S( []( Ctx & c ) {
          pv_T( c, []( dvec3_t const & P, dvec3_t const & V, dvec3_t const & T, dvec3_t & O ) { point_and_velocity_Trtn_to_Txyz( P, V, T, O ); } );
        } ) },
      { "point_and_velocity_Txyz_to_Trtn", S( []( Ctx & c ) {
          pv_T( c, []( dvec3_t const & P, dvec3_t const & V, dvec3_t const & T, dvec3_t & O ) { point_and_velocity_Txyz_to_Trtn( P, V, T, O ); } );
        } ) },
      // [A,b] = equinoctial_matrix(EQ,L,muS): A is 6 x 3 (x N)
      { "equinoctial_matrix", S( []( Ctx & c ) {
          c.need( 3, 3 );
          EQArr E  = EQArr::read( c.arg( 0 ) );
          Arr   L  = c.arr( 1 );
          Arr   mu = c.arr( 2 );
          Arr   shape = make_out( 1, E.list( { &L, &mu } ) );
          Arr   A( 18, shape.N );
          Arr   b = Arr::like( shape );
          for ( size_t j = 0; j < shape.N; ++j ) {
            real_type M[6][3];
            b.at( 0, j ) = equinoctial_matrix( E.at( j ), L( 0, j ), mu( 0, j ), M );
            for ( size_t r = 0; r < 6; ++r )
              for ( size_t k = 0; k < 3; ++k ) A.at( r + 6 * k, j ) = M[r][k];
          }
          c.out( 0, A.to_mx_matrix( 6, 3 ) );
          c.out( 1, b );
        } ) },

      // ---- checks and info of the structs ------------------------------------
      { "equinoctial_sanity_check", S( []( Ctx & c ) {
          c.need( 1, 1 );
          EQArr E = EQArr::read( c.arg( 0 ) );
          Arr   R = make_out( 1, E.list() );
          for ( size_t j = 0; j < R.N; ++j ) R.at( 0, j ) = E.at( j ).sanity_check() ? 1 : 0;
          c.out( 0, R.to_mx_logical() );
        } ) },
      { "equinoctial_is_singular", S( []( Ctx & c ) {
          c.need( 1, 2 );
          EQArr  E   = EQArr::read( c.arg( 0 ) );
          double tol = c.nargs() > 1 ? c.scalar( 1 ) : 1e-8;
          Arr    R   = make_out( 1, E.list() );
          for ( size_t j = 0; j < R.N; ++j ) R.at( 0, j ) = E.at( j ).is_singular( tol ) ? 1 : 0;
          c.out( 0, R.to_mx_logical() );
        } ) },
      { "keplerian_sanity_check", S( []( Ctx & c ) {
          c.need( 1, 2 );
          KArr K   = KArr::read( c.arg( 0 ) );
          bool hyp = c.nargs() > 1 ? c.flag( 1 ) : false;
          Arr  R   = make_out( 1, K.list() );
          for ( size_t j = 0; j < R.N; ++j ) R.at( 0, j ) = K.at( j ).sanity_check( hyp ) ? 1 : 0;
          c.out( 0, R.to_mx_logical() );
        } ) },
      { "keplerian_is_singular", S( []( Ctx & c ) {
          c.need( 1, 3 );
          KArr   K     = KArr::read( c.arg( 0 ) );
          double tol_i = c.nargs() > 1 ? c.scalar( 1 ) : 1e-8;
          double tol_e = c.nargs() > 2 ? c.scalar( 2 ) : 1e-8;
          Arr    R     = make_out( 1, K.list() );
          for ( size_t j = 0; j < R.N; ++j ) R.at( 0, j ) = K.at( j ).is_singular( tol_i, tol_e ) ? 1 : 0;
          c.out( 0, R.to_mx_logical() );
        } ) },
      { "equinoctial_info", S( []( Ctx & c ) {
          c.need( 1, 1 );
          EQArr E = EQArr::read( c.arg( 0 ) );
          check( E.N == 1, "equinoctial_info: a single set of elements is expected" );
          std::ostringstream s;
          E.at( 0 ).info( s );
          c.out_str( 0, s.str() );
        } ) },
      { "keplerian_info", S( []( Ctx & c ) {
          c.need( 1, 1 );
          KArr K = KArr::read( c.arg( 0 ) );
          check( K.N == 1, "keplerian_info: a single set of elements is expected" );
          std::ostringstream s;
          K.at( 0 ).info( s );
          c.out_str( 0, s.str() );
        } ) },
    };
    return T;
  }

}  // namespace AstroMex

extern "C" void mexFunction( int nlhs, mxArray * plhs[], int nrhs, mxArray const * prhs[] )
{
  AstroMex::dispatch( "AstroKeplerMexWrapper", AstroMex::table(), nlhs, plhs, nrhs, prhs );
}

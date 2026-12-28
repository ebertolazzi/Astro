/****************************************************************************\
  Copyright (c) Enrico Bertolazzi 2016-2026
  All Rights Reserved.

  This program is distributed in the hope that it will be useful,
  but WITHOUT ANY WARRANTY; without even the implied warranty of
  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.
  See the file license.txt for more details.
\****************************************************************************/

//
// file: mex_AstroDynamicsMexWrapper.cc
//
// MEX wrapper of include/Astro/Dynamics.hxx (see lib/AstroDynamics.m):
//
//   res = AstroDynamicsMexWrapper( 'command', ... )
//
// The Quaternionic struct has the fields p,f,g,q0,q1,q2,q3,theta (scalars or
// vectors).  The quaternions are 4 x N, the rotation matrices 3 x 3 (x N).
//

#include "AstroMex.hh"

namespace AstroMex {

  static Table const & table()
  {
    static Table const T = {
      // R = quaternion_to_rotation(q): q is 4 x N, R is 3 x 3 (x N)
      { "quaternion_to_rotation", S( []( Ctx & c ) {
          c.need( 1, 1 );
          Arr q = c.arr( 0, 4 );
          Arr R( 9, q.N );
          for ( size_t j = 0; j < q.N; ++j ) {
            dvec4_t qq( q( 0, j ), q( 1, j ), q( 2, j ), q( 3, j ) );
            dmat3_t M = quaternion_to_rotation( qq );
            for ( size_t r = 0; r < 3; ++r )
              for ( size_t k = 0; k < 3; ++k ) R.at( r + 3 * k, j ) = M( static_cast<Eigen::Index>( r ), static_cast<Eigen::Index>( k ) );
          }
          c.out( 0, R.to_mx_3x3() );
        } ) },
      // q = rotation_to_quaternion(R): R is 3 x 3 (x N), q is 4 x N
      { "rotation_to_quaternion", S( []( Ctx & c ) {
          c.need( 1, 1 );
          Arr R = c.arr( 0, 9, true );
          Arr q( 4, R.N );
          for ( size_t j = 0; j < R.N; ++j ) {
            Eigen::Map<dmat3_t const> M( &R.v[9 * j] );
            dvec4_t                   qq = rotation_to_quaternion( dmat3_t( M ) );
            for ( Eigen::Index k = 0; k < 4; ++k ) q.at( static_cast<size_t>( k ), j ) = qq( k );
          }
          c.out( 0, q );
        } ) },
      // [P,V] = quaternionic_to_point_and_velocity(Q,muS)
      { "quaternionic_to_point_and_velocity", S( []( Ctx & c ) {
          c.need( 2, 2 );
          QArr Q  = QArr::read( c.arg( 0 ) );
          Arr  mu = c.arr( 1 );
          Arr  P  = make_out( 3, Q.list( { &mu } ) );
          Arr  V( 3, P.N );
          for ( size_t j = 0; j < P.N; ++j ) {
            dvec3_t p, v;
            quaternionic_to_point_and_velocity( Q.at( j ), mu( 0, j ), p, v );
            put3( P, j, p );
            put3( V, j, v );
          }
          c.out( 0, P );
          c.out( 1, V );
        } ) },
      // Q = point_and_velocity_to_quaternionic(P,V,muS)
      { "point_and_velocity_to_quaternionic", S( []( Ctx & c ) {
          c.need( 3, 3 );
          Arr P = c.arr( 0, 3 ), V = c.arr( 1, 3 ), mu = c.arr( 2 );
          Arr shape = make_out( 1, { &P, &V, &mu } );
          QOut o( shape );
          for ( size_t j = 0; j < shape.N; ++j ) {
            Quaternionic Q{};
            point_and_velocity_to_quaternionic( vec3( P, j ), vec3( V, j ), mu( 0, j ), Q );
            o.set( j, Q );
          }
          c.out( 0, o.to_mx() );
        } ) },
      // Q = equinoctial_to_quaternionic(EQ,L)
      { "equinoctial_to_quaternionic", S( []( Ctx & c ) {
          c.need( 2, 2 );
          EQArr E = EQArr::read( c.arg( 0 ) );
          Arr   L = c.arr( 1 );
          Arr   shape = make_out( 1, E.list( { &L } ) );
          QOut  o( shape );
          for ( size_t j = 0; j < shape.N; ++j ) {
            Quaternionic Q{};
            equinoctial_to_quaternionic( E.at( j ), L( 0, j ), Q );
            o.set( j, Q );
          }
          c.out( 0, o.to_mx() );
        } ) },
      // [EQ,L] = quaternionic_to_equinoctial(Q)
      { "quaternionic_to_equinoctial", S( []( Ctx & c ) {
          c.need( 1, 1 );
          QArr Q = QArr::read( c.arg( 0 ) );
          Arr  shape = make_out( 1, Q.list() );
          EQOut o( shape );
          Arr   L = Arr::like( shape );
          for ( size_t j = 0; j < shape.N; ++j ) {
            Equinoctial E{};
            real_type   l;
            quaternionic_to_equinoctial( Q.at( j ), E, l );
            o.set( j, E );
            L.at( 0, j ) = l;
          }
          c.out( 0, o.to_mx() );
          c.out( 1, L );
        } ) },
      // dX = cartesian_eom(P,V,Trtn,muS)   (6 x N)
      { "cartesian_eom", S( []( Ctx & c ) {
          c.need( 4, 4 );
          Arr P = c.arr( 0, 3 ), V = c.arr( 1, 3 ), T = c.arr( 2, 3 ), mu = c.arr( 3 );
          Arr R = make_out( 6, { &P, &V, &T, &mu } );
          for ( size_t j = 0; j < R.N; ++j ) cartesian_eom( vec3( P, j ), vec3( V, j ), vec3( T, j ), mu( 0, j ), R.col( j ) );
          c.out( 0, R );
        } ) },
      // dX = keplerian_eom(K,M,Trtn,muS)   (6 x N)
      { "keplerian_eom", S( []( Ctx & c ) {
          c.need( 4, 4 );
          KArr K = KArr::read( c.arg( 0 ) );
          Arr  M = c.arr( 1 ), T = c.arr( 2, 3 ), mu = c.arr( 3 );
          Arr  R = make_out( 6, K.list( { &M, &T, &mu } ) );
          for ( size_t j = 0; j < R.N; ++j ) keplerian_eom( K.at( j ), M( 0, j ), vec3( T, j ), mu( 0, j ), R.col( j ) );
          c.out( 0, R );
        } ) },
      // dX = equinoctial_eom(EQ,L,Trtn,muS)   (6 x N)
      { "equinoctial_eom", S( []( Ctx & c ) {
          c.need( 4, 4 );
          EQArr E = EQArr::read( c.arg( 0 ) );
          Arr   L = c.arr( 1 ), T = c.arr( 2, 3 ), mu = c.arr( 3 );
          Arr   R = make_out( 6, E.list( { &L, &T, &mu } ) );
          for ( size_t j = 0; j < R.N; ++j ) equinoctial_eom( E.at( j ), L( 0, j ), vec3( T, j ), mu( 0, j ), R.col( j ) );
          c.out( 0, R );
        } ) },
      // dX = quaternionic_eom(Q,Trtn,muS)   (8 x N)
      { "quaternionic_eom", S( []( Ctx & c ) {
          c.need( 3, 3 );
          QArr Q = QArr::read( c.arg( 0 ) );
          Arr  T = c.arr( 1, 3 ), mu = c.arr( 2 );
          Arr  R = make_out( 8, Q.list( { &T, &mu } ) );
          for ( size_t j = 0; j < R.N; ++j ) quaternionic_eom( Q.at( j ), vec3( T, j ), mu( 0, j ), R.col( j ) );
          c.out( 0, R );
        } ) },
      { "quaternionic_sanity_check", S( []( Ctx & c ) {
          c.need( 1, 2 );
          QArr   Q   = QArr::read( c.arg( 0 ) );
          double tol = c.nargs() > 1 ? c.scalar( 1 ) : 1e-8;
          Arr    R   = make_out( 1, Q.list() );
          for ( size_t j = 0; j < R.N; ++j ) R.at( 0, j ) = Q.at( j ).sanity_check( tol ) ? 1 : 0;
          c.out( 0, R.to_mx_logical() );
        } ) },
      { "quaternionic_info", S( []( Ctx & c ) {
          c.need( 1, 1 );
          QArr Q = QArr::read( c.arg( 0 ) );
          check( Q.N == 1, "quaternionic_info: a single set of elements is expected" );
          std::ostringstream s;
          Q.at( 0 ).info( s );
          c.out_str( 0, s.str() );
        } ) },
    };
    return T;
  }

}  // namespace AstroMex

extern "C" void mexFunction( int nlhs, mxArray * plhs[], int nrhs, mxArray const * prhs[] )
{
  AstroMex::dispatch( "AstroDynamicsMexWrapper", AstroMex::table(), nlhs, plhs, nrhs, prhs );
}

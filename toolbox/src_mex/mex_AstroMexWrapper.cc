/****************************************************************************\
  Copyright (c) Enrico Bertolazzi 2016-2026
  All Rights Reserved.

  This program is distributed in the hope that it will be useful,
  but WITHOUT ANY WARRANTY; without even the implied warranty of
  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.
  See the file license.txt for more details.
\****************************************************************************/

//
// file: mex_AstroMexWrapper.cc
//
// MEX wrapper of the class AstroLib::Astro (see lib/Astro.m):
//
//   obj = AstroMexWrapper( 'new' [, name] );
//         AstroMexWrapper( 'delete', obj );
//   res = AstroMexWrapper( 'command', obj, ... );
//
// Times, anomalies and longitudes are arrays (the result has the same shape),
// vectors are returned as 3 x N, gradients as 6 x N, Jacobians as 3 x 6 (N=1).
//

#include "AstroMex.hh"

namespace AstroMex {

  // --------------------------------------------------------------------------
  // building blocks of the table
  // --------------------------------------------------------------------------

  // no argument -> scalar
#define A_S0( NAME, ... )                                  \
  { NAME, O( []( Ctx & c ) {                               \
      Astro const & A = c.obj<Astro>();                    \
      c.need( 0, 0 );                                      \
      c.out_scalar( 0, ( __VA_ARGS__ ) );                  \
    } ) }

  // array x -> array (the expression uses A and x)
#define A_X2S( NAME, ... )                                 \
  { NAME, O( []( Ctx & c ) {                               \
      Astro const & A = c.obj<Astro>();                    \
      map1( c, [&]( double x ) { return ( __VA_ARGS__ ); } ); \
    } ) }

  // array x -> 3 x N (CALL uses A, x and the pointer V[3])
#define A_X2V3( NAME, CALL )                               \
  { NAME, O( []( Ctx & c ) {                               \
      Astro const & A = c.obj<Astro>();                    \
      c.need( 1, 1 );                                      \
      Arr X = c.arr( 0 );                                  \
      Arr R( 3, X.N );                                     \
      for ( size_t j = 0; j < X.N; ++j ) {                 \
        double x = X( 0, j );                              \
        real_type * V = R.col( j );                        \
        CALL;                                              \
      }                                                    \
      c.out( 0, R );                                       \
    } ) }

  // array x -> [value, gradient 6 x N]  (CALL returns the value and fills G[6])
#define A_X2G6( NAME, CALL )                               \
  { NAME, O( []( Ctx & c ) {                               \
      Astro const & A = c.obj<Astro>();                    \
      c.need( 1, 1 );                                      \
      Arr X = c.arr( 0 );                                  \
      Arr R = Arr::like( X );                              \
      Arr Gr( 6, X.N );                                    \
      for ( size_t j = 0; j < X.N; ++j ) {                 \
        double x = X( 0, j );                              \
        real_type * G = Gr.col( j );                       \
        R.at( 0, j ) = ( CALL );                           \
      }                                                    \
      c.out( 0, R );                                       \
      c.out( 1, Gr );                                      \
    } ) }

  // no argument -> gradient 6 x 1
#define A_G6( NAME, CALL )                                 \
  { NAME, O( []( Ctx & c ) {                               \
      Astro const & A = c.obj<Astro>();                    \
      c.need( 0, 0 );                                      \
      Arr Gr( 6, 1 );                                      \
      real_type * G = Gr.col( 0 );                         \
      CALL;                                                \
      c.out( 0, Gr );                                      \
    } ) }

  // array x -> 3 x 6 Jacobian (CALL uses A, x and J[3][6])
#define A_X2J( NAME, CALL )                                \
  { NAME, O( []( Ctx & c ) {                               \
      Astro const & A = c.obj<Astro>();                    \
      c.need( 1, 1 );                                      \
      Arr X = c.arr( 0 );                                  \
      check( X.N == 1, "the Jacobian is computed for one value at a time" ); \
      double x = X( 0, 0 );                                \
      real_type J[3][6];                                   \
      CALL;                                                \
      Arr R( 3, 6 );                                       \
      R.rows = 3; R.N = 6;                                 \
      for ( int r = 0; r < 3; ++r )                        \
        for ( int k = 0; k < 6; ++k ) R.at( static_cast<size_t>(r), static_cast<size_t>(k) ) = J[r][k]; \
      c.out( 0, R );                                       \
    } ) }

  // --------------------------------------------------------------------------
  // setup helpers
  // --------------------------------------------------------------------------

  static string struct_name( mxArray const * s, string const & def )
  {
    mxArray const * f = mxGetField( s, 0, "name" );
    if ( f == nullptr ) return def;
    check( mxIsChar( f ), "the field 'name' must be a string" );
    char * n = mxArrayToString( f );
    string r( n );
    mxFree( n );
    return r;
  }

  static double sfield( mxArray const * s, char const * name ) { return field( s, name ).scalar(); }

  static void setup_Keplerian_from_struct( Astro & A, mxArray const * s, string const & name )
  {
    check( mxIsStruct( s ) && mxGetNumberOfElements( s ) == 1, "a scalar struct was expected" );
    A.setup_Keplerian(
      struct_name( s, name ), sfield( s, "t0" ), sfield( s, "a" ), sfield( s, "e" ), sfield( s, "Omega" ), sfield( s, "omega" ), sfield( s, "i" ),
      sfield( s, "M0" ), sfield( s, "muS" ) );
  }

  static void setup_Equinoctial_from_struct( Astro & A, mxArray const * s, string const & name )
  {
    check( mxIsStruct( s ) && mxGetNumberOfElements( s ) == 1, "a scalar struct was expected" );
    Arr retro = field( s, "retrograde", 1, false, 0 );
    // the true longitude at the epoch is the field L (or L0)
    double L0 = field( s, mxGetField( s, 0, "L" ) != nullptr ? "L" : "L0" ).scalar();
    A.setup_Equinoctial(
      struct_name( s, name ), sfield( s, "t0" ), sfield( s, "p" ), sfield( s, "f" ), sfield( s, "g" ), sfield( s, "h" ), sfield( s, "k" ),
      retro.scalar() != 0, L0, sfield( s, "muS" ) );
  }

  // --------------------------------------------------------------------------
  // the table
  // --------------------------------------------------------------------------

  static Table const & table()
  {
    static Table const T = {
      // ---- life cycle ------------------------------------------------------
      { "new", S( []( Ctx & c ) {
          c.need( 0, 1 );
          Astro * ptr = c.nargs() == 0 ? new Astro() : new Astro( c.str( 0 ) );
          c.out( 0, Utils::mex_convert_ptr_to_mx<Astro>( ptr ) );
        } ) },
      { "delete", O( []( Ctx & c ) {
          c.need( 0, 0 );
          mxArray const * h = c.prhs[1];
          Utils::mex_destroy_object<Astro>( h );
        } ) },
      { "copy", O( []( Ctx & c ) {
          c.need( 0, 0 );
          c.out( 0, Utils::mex_convert_ptr_to_mx<Astro>( new Astro( c.obj<Astro>() ) ) );
        } ) },
      { "name", O( []( Ctx & c ) {
          c.need( 0, 0 );
          c.out_str( 0, string( c.obj<Astro>().name() ) );
        } ) },
      { "info", O( []( Ctx & c ) {
          c.need( 0, 0 );
          c.out_str( 0, c.obj<Astro>().info() );
        } ) },
      { "check_for_consistency", O( []( Ctx & c ) {
          c.need( 0, 0 );
          c.out_bool( 0, c.obj<Astro>().check_for_consistency() );
        } ) },

      // ---- setup -----------------------------------------------------------
      // ('setup_Keplerian',obj,name,t0,a,e,Omega,omega,i,M0,muS) or ('setup_Keplerian',obj,struct)
      { "setup_Keplerian", O( []( Ctx & c ) {
          Astro & A = c.obj<Astro>();
          c.need( 1, 9 );
          if ( c.nargs() == 1 )
            setup_Keplerian_from_struct( A, c.arg( 0 ), string( A.name() ) );
          else {
            c.need( 9, 9 );
            A.setup_Keplerian(
              c.str( 0 ), c.scalar( 1 ), c.scalar( 2 ), c.scalar( 3 ), c.scalar( 4 ), c.scalar( 5 ), c.scalar( 6 ), c.scalar( 7 ), c.scalar( 8 ) );
          }
        } ) },
      // ('setup_Equinoctial',obj,name,t0,p,f,g,h,k,retrograde,L,muS) or ('setup_Equinoctial',obj,struct)
      { "setup_Equinoctial", O( []( Ctx & c ) {
          Astro & A = c.obj<Astro>();
          c.need( 1, 10 );
          if ( c.nargs() == 1 )
            setup_Equinoctial_from_struct( A, c.arg( 0 ), string( A.name() ) );
          else {
            c.need( 10, 10 );
            A.setup_Equinoctial(
              c.str( 0 ), c.scalar( 1 ), c.scalar( 2 ), c.scalar( 3 ), c.scalar( 4 ), c.scalar( 5 ), c.scalar( 6 ), c.flag( 7 ), c.scalar( 8 ),
              c.scalar( 9 ) );
          }
        } ) },
      // ('setup',obj,struct): Keplerian if the struct has the field 'i', equinoctial otherwise
      { "setup", O( []( Ctx & c ) {
          Astro & A = c.obj<Astro>();
          c.need( 1, 1 );
          mxArray const * s = c.arg( 0 );
          check( mxIsStruct( s ) && mxGetNumberOfElements( s ) == 1, "a scalar struct was expected" );
          if ( mxGetField( s, 0, "i" ) != nullptr )
            setup_Keplerian_from_struct( A, s, string( A.name() ) );
          else
            setup_Equinoctial_from_struct( A, s, string( A.name() ) );
        } ) },
      // ('setup_using_point_and_velocity',obj,[name,]P,V,muS,t0)
      { "setup_using_point_and_velocity", O( []( Ctx & c ) {
          Astro & A = c.obj<Astro>();
          c.need( 4, 5 );
          int k = c.nargs() - 4;
          Arr P = c.arr( k, 3 );
          Arr V = c.arr( k + 1, 3 );
          check( P.N == 1 && V.N == 1, "P and V must be 3-vectors" );
          if ( k == 1 )
            A.setup_using_point_and_velocity( c.str( 0 ), vec3( P, 0 ), vec3( V, 0 ), c.scalar( k + 2 ), c.scalar( k + 3 ) );
          else
            A.setup_using_point_and_velocity( vec3( P, 0 ), vec3( V, 0 ), c.scalar( k + 2 ), c.scalar( k + 3 ) );
        } ) },
      { "make_retrograde", O( []( Ctx & c ) { c.need( 0, 0 ); c.obj<Astro>().make_retrograde(); } ) },
      { "make_not_retrograde", O( []( Ctx & c ) { c.need( 0, 0 ); c.obj<Astro>().make_not_retrograde(); } ) },

      // ---- elements --------------------------------------------------------
      { "get_EQ", O( []( Ctx & c ) {
          c.need( 0, 0 );
          Equinoctial const & E = c.obj<Astro>().get_EQ();
          EQOut               o( Arr( 1, 1 ) );
          o.set( 0, E );
          c.out( 0, o.to_mx() );
        } ) },
      { "get_K", O( []( Ctx & c ) {
          c.need( 0, 0 );
          Keplerian const & K = c.obj<Astro>().get_K();
          KOut              o( Arr( 1, 1 ) );
          o.set( 0, K );
          c.out( 0, o.to_mx() );
        } ) },
      { "get_Keplerian_orbital", O( []( Ctx & c ) {
          c.need( 0, 0 );
          real_type e, a, i, Om, om;
          c.obj<Astro>().get_Keplerian_orbital( e, a, i, Om, om );
          c.out_scalar( 0, e );
          c.out_scalar( 1, a );
          c.out_scalar( 2, i );
          c.out_scalar( 3, Om );
          c.out_scalar( 4, om );
        } ) },
      { "get_Equinoctial_orbital", O( []( Ctx & c ) {
          c.need( 0, 0 );
          real_type p, f, g, h, k;
          c.obj<Astro>().get_Equinoctial_orbital( p, f, g, h, k );
          c.out_scalar( 0, p );
          c.out_scalar( 1, f );
          c.out_scalar( 2, g );
          c.out_scalar( 3, h );
          c.out_scalar( 4, k );
        } ) },
      A_S0( "p_orbital", A.p_orbital() ),
      A_S0( "f_orbital", A.f_orbital() ),
      A_S0( "g_orbital", A.g_orbital() ),
      A_S0( "h_orbital", A.h_orbital() ),
      A_S0( "k_orbital", A.k_orbital() ),
      { "retrograde", O( []( Ctx & c ) { c.need( 0, 0 ); c.out_bool( 0, c.obj<Astro>().retrograde() ); } ) },
      A_S0( "a_orbital", A.a_orbital() ),
      A_S0( "e_orbital", A.e_orbital() ),
      A_S0( "i_orbital", A.i_orbital() ),
      A_S0( "Omega_orbital", A.Omega_orbital() ),
      A_S0( "omega_orbital", A.omega_orbital() ),
      A_S0( "t0_orbital", A.t0_orbital() ),
      A_S0( "M0_orbital", A.M0_orbital() ),
      A_S0( "L0_orbital", A.L0_orbital() ),
      A_S0( "theta0_orbital", A.theta0_orbital() ),
      A_S0( "get_muS", A.get_muS() ),
      A_S0( "period", A.period() ),
      A_S0( "apoapsis", A.apoapsis() ),
      A_S0( "periapsis", A.periapsis() ),
      A_S0( "orbit_energy", A.orbit_energy() ),
      A_S0( "latitude_of_periapsis", A.latitude_of_periapsis() ),
      A_S0( "latitude_of_apoapsis", A.latitude_of_apoapsis() ),
      A_S0( "E0_angle", A.E0_angle() ),
      A_S0( "H0_angle", A.H0_angle() ),

      // ---- anomalies, longitude, time --------------------------------------
      A_X2S( "mean_anomaly", A.mean_anomaly( x ) ),
      A_X2S( "true_anomaly", A.true_anomaly( x ) ),
      A_X2S( "L_orbital", A.L_orbital( x ) ),
      A_X2S( "L_orbital_D", A.L_orbital_D( x ) ),
      A_X2S( "L_orbital_DD", A.L_orbital_DD( x ) ),
      { "L_orbital2", O( []( Ctx & c ) {
          Astro const & A = c.obj<Astro>();
          map2( c, [&]( double t0, double dt ) { return A.L_orbital( t0, dt ); } );
        } ) },
      A_X2S( "number_of_revolution", static_cast<double>( A.number_of_revolution( x ) ) ),
      { "time_from_L_angle", O( []( Ctx & c ) {
          Astro const & A = c.obj<Astro>();
          map2( c, [&]( double t, double L ) { return A.time_from_L_angle( t, L ); } );
        } ) },
      A_X2S( "radius", A.radius( x ) ),
      A_X2S( "absolute_velocity", A.absolute_velocity( x ) ),
      A_X2S( "absolute_velocity_by_angle", A.absolute_velocity_by_angle( x ) ),
      A_X2S( "L_from_true_anomaly", A.L_from_true_anomaly( x ) ),
      A_X2S( "radius_by_L", A.radius_by_L( x ) ),
      A_X2S( "radius_by_L_D", A.radius_by_L_D( x ) ),
      A_X2S( "radius_by_L_DD", A.radius_by_L_DD( x ) ),
      A_X2S( "E_angle", A.E_angle( x ) ),
      A_X2S( "H_angle", A.H_angle( x ) ),
      // E = E(M) and its derivatives: ('mean_anomaly_to_E',obj,M,nderiv) -> (nderiv+1) x N
      { "mean_anomaly_to_E", O( []( Ctx & c ) {
          Astro const & A = c.obj<Astro>();
          c.need( 2, 2 );
          Arr     M = c.arr( 0 );
          integer n = c.integer_arg( 1 );
          check( n >= 0 && n <= 3, "nderiv must be in 0..3" );
          Arr R( static_cast<size_t>( n ) + 1, M.N );
          for ( size_t j = 0; j < M.N; ++j ) A.mean_anomaly_to_E( M( 0, j ), R.col( j ), n );
          c.out( 0, R );
        } ) },
      { "mean_anomaly_to_H", O( []( Ctx & c ) {
          Astro const & A = c.obj<Astro>();
          c.need( 2, 2 );
          Arr     M = c.arr( 0 );
          integer n = c.integer_arg( 1 );
          check( n >= 0 && n <= 3, "nderiv must be in 0..3" );
          Arr R( static_cast<size_t>( n ) + 1, M.N );
          for ( size_t j = 0; j < M.N; ++j ) A.mean_anomaly_to_H( M( 0, j ), R.col( j ), n );
          c.out( 0, R );
        } ) },
      { "eval_E", O( []( Ctx & c ) {
          Astro const & A = c.obj<Astro>();
          c.need( 2, 2 );
          Arr     t = c.arr( 0 );
          integer n = c.integer_arg( 1 );
          check( n >= 0 && n <= 3, "nderiv must be in 0..3" );
          Arr R( static_cast<size_t>( n ) + 1, t.N );
          for ( size_t j = 0; j < t.N; ++j ) A.eval_E( t( 0, j ), R.col( j ), n );
          c.out( 0, R );
        } ) },
      { "eval_L", O( []( Ctx & c ) {
          Astro const & A = c.obj<Astro>();
          c.need( 2, 2 );
          Arr     t = c.arr( 0 );
          integer n = c.integer_arg( 1 );
          check( n >= 0 && n <= 3, "nderiv must be in 0..3" );
          Arr R( static_cast<size_t>( n ) + 1, t.N );
          for ( size_t j = 0; j < t.N; ++j ) A.eval_L( t( 0, j ), R.col( j ), n );
          c.out( 0, R );
        } ) },

      // ---- Cartesian state -------------------------------------------------
      A_X2V3( "position", A.position( x, V ) ),
      A_X2V3( "velocity", A.velocity( x, V ) ),
      A_X2V3( "acceleration", A.acceleration( x, V ) ),
      A_X2V3( "jerk", A.jerk( x, V ) ),
      A_X2V3( "position_by_L", A.position_by_L( x, V ) ),
      A_X2V3( "velocity_by_L", A.velocity_by_L( x, V ) ),
      A_X2S( "x_position", A.x_position( x ) ),
      A_X2S( "y_position", A.y_position( x ) ),
      A_X2S( "z_position", A.z_position( x ) ),
      A_X2S( "x_velocity", A.x_velocity( x ) ),
      A_X2S( "y_velocity", A.y_velocity( x ) ),
      A_X2S( "z_velocity", A.z_velocity( x ) ),
      A_X2S( "x_acceleration", A.x_acceleration( x ) ),
      A_X2S( "y_acceleration", A.y_acceleration( x ) ),
      A_X2S( "z_acceleration", A.z_acceleration( x ) ),
      A_X2S( "x_jerk", A.x_jerk( x ) ),
      A_X2S( "y_jerk", A.y_jerk( x ) ),
      A_X2S( "z_jerk", A.z_jerk( x ) ),
      { "position_and_velocity", O( []( Ctx & c ) {
          Astro const & A = c.obj<Astro>();
          c.need( 1, 1 );
          Arr t = c.arr( 0 );
          Arr P( 3, t.N ), V( 3, t.N );
          for ( size_t j = 0; j < t.N; ++j ) {
            dvec3_t p, v;
            A.position_and_velocity( t( 0, j ), p, v );
            put3( P, j, p );
            put3( V, j, v );
          }
          c.out( 0, P );
          c.out( 1, V );
        } ) },

      // ---- frames ----------------------------------------------------------
      { "normal", O( []( Ctx & c ) {
          c.need( 0, 0 );
          Arr R( 3, 1 );
          c.obj<Astro>().normal( R.col( 0 ) );
          c.out( 0, R );
        } ) },
      { "ellipse_frame", O( []( Ctx & c ) {
          c.need( 0, 0 );
          real_type M[3][3];
          c.obj<Astro>().ellipse_frame( M );
          Arr R( 9, 1 );
          for ( size_t r = 0; r < 3; ++r ) for ( size_t k = 0; k < 3; ++k ) R.at( r + 3 * k, 0 ) = M[r][k];
          c.out( 0, R.to_mx_3x3() );
        } ) },
      { "local_frame_by_L", O( []( Ctx & c ) {
          Astro const & A = c.obj<Astro>();
          c.need( 1, 1 );
          Arr L = c.arr( 0 );
          Arr R( 9, L.N );
          for ( size_t j = 0; j < L.N; ++j ) {
            real_type M[3][3];
            A.local_frame_by_L( L( 0, j ), M );
            for ( size_t r = 0; r < 3; ++r ) for ( size_t k = 0; k < 3; ++k ) R.at( r + 3 * k, j ) = M[r][k];
          }
          c.out( 0, R.to_mx_3x3() );
        } ) },
      { "local_frame", O( []( Ctx & c ) {
          Astro const & A = c.obj<Astro>();
          c.need( 1, 1 );
          Arr t = c.arr( 0 );
          Arr R( 9, t.N );
          for ( size_t j = 0; j < t.N; ++j ) {
            real_type M[3][3];
            A.local_frame( t( 0, j ), M );
            for ( size_t r = 0; r < 3; ++r ) for ( size_t k = 0; k < 3; ++k ) R.at( r + 3 * k, j ) = M[r][k];
          }
          c.out( 0, R.to_mx_3x3() );
        } ) },

      // ---- gradients and Jacobians with respect to (p,f,g,h,k,L) -----------
      A_G6( "theta0_EQ_gradient", A.theta0_EQ_gradient( G ) ),
      A_G6( "M0_EQ_gradient", A.M0_EQ_gradient( G ) ),
      A_G6( "E0_EQ_gradient", (void) A.E0_EQ_gradient( G ) ),
      A_G6( "H0_EQ_gradient", (void) A.H0_EQ_gradient( G ) ),
      A_X2G6( "E_EQ_gradient", A.E_EQ_gradient( x, G ) ),
      A_X2G6( "H_EQ_gradient", A.H_EQ_gradient( x, G ) ),
      A_X2G6( "L_orbital_EQ_gradient", A.L_orbital_EQ_gradient( x, G ) ),
      { "radius_EQ_gradient", O( []( Ctx & c ) {
          Astro const & A = c.obj<Astro>();
          c.need( 1, 1 );
          Arr t = c.arr( 0 );
          Arr G( 6, t.N );
          for ( size_t j = 0; j < t.N; ++j ) A.radius_EQ_gradient( t( 0, j ), G.col( j ) );
          c.out( 0, G );
        } ) },
      { "absolute_velocity_EQ_gradient", O( []( Ctx & c ) {
          Astro const & A = c.obj<Astro>();
          c.need( 1, 1 );
          Arr t = c.arr( 0 );
          Arr G( 6, t.N );
          for ( size_t j = 0; j < t.N; ++j ) A.absolute_velocity_EQ_gradient( t( 0, j ), G.col( j ) );
          c.out( 0, G );
        } ) },
      A_X2J( "position0_EQ_jacobian", A.position0_EQ_jacobian( J, x ) ),
      A_X2J( "velocity0_EQ_jacobian", A.velocity0_EQ_jacobian( J, x ) ),
      A_X2J( "position_EQ_jacobian", A.position_EQ_jacobian( x, J ) ),
      A_X2J( "velocity_EQ_jacobian", A.velocity_EQ_jacobian( x, J ) ),
      A_X2J( "position_EQ_jacobian_FD", A.position_EQ_jacobian_FD( x, J ) ),
      A_X2J( "velocity_EQ_jacobian_FD", A.velocity_EQ_jacobian_FD( x, J ) ),
    };
    return T;
  }

}  // namespace AstroMex

extern "C" void mexFunction( int nlhs, mxArray * plhs[], int nrhs, mxArray const * prhs[] )
{
  AstroMex::dispatch( "AstroMexWrapper", AstroMex::table(), nlhs, plhs, nrhs, prhs );
}

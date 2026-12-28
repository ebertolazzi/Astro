/****************************************************************************\
  Copyright (c) Enrico Bertolazzi 2016-2026
  All Rights Reserved.

  This program is distributed in the hope that it will be useful,
  but WITHOUT ANY WARRANTY; without even the implied warranty of
  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.
  See the file license.txt for more details.
\****************************************************************************/

//
// file: mex_AstroEnvironmentMexWrapper.cc
//
// MEX wrapper of include/Astro/Environment.hxx (see lib/AstroEnvironment.m
// and lib/AstroSunAnalytic.m):
//
//   res = AstroEnvironmentMexWrapper( 'command', ... )
//
// The Environment struct has the fields j2, planet_radius, drag, drag_radius,
// scale_height, planet_rate, j2_mean_inplane (missing fields take the default
// value of the C++ struct).  The class SunAnalytic is handled with the
// commands 'sun_new', 'sun_delete', 'sun_*'.
//

#include "AstroMex.hh"

namespace AstroMex {

  static Environment read_environment( mxArray const * s )
  {
    Environment const D{};
    Environment       E;
    E.j2              = field( s, "j2", 1, false, D.j2 ).scalar();
    E.planet_radius   = field( s, "planet_radius", 1, false, D.planet_radius ).scalar();
    E.drag            = field( s, "drag", 1, false, D.drag ).scalar();
    E.drag_radius     = field( s, "drag_radius", 1, false, D.drag_radius ).scalar();
    E.scale_height    = field( s, "scale_height", 1, false, D.scale_height ).scalar();
    E.planet_rate     = field( s, "planet_rate", 1, false, D.planet_rate ).scalar();
    E.j2_mean_inplane = field( s, "j2_mean_inplane", 1, false, D.j2_mean_inplane ? 1 : 0 ).scalar() != 0;
    return E;
  }

  static mxArray * environment_to_struct( Environment const & E )
  {
    StructOut s;
    s.add( "j2", E.j2 );
    s.add( "planet_radius", E.planet_radius );
    s.add( "drag", E.drag );
    s.add( "drag_radius", E.drag_radius );
    s.add( "scale_height", E.scale_height );
    s.add( "planet_rate", E.planet_rate );
    s.add( "j2_mean_inplane", mxCreateLogicalScalar( E.j2_mean_inplane ) );
    return s.get();
  }

  template <typename F> static void env_PVmu( Ctx const & c, F && f )
  {
    c.need( 4, 4 );
    Environment E  = read_environment( c.arg( 0 ) );
    Arr         P  = c.arr( 1, 3 ), V = c.arr( 2, 3 ), mu = c.arr( 3 );
    Arr         R  = make_out( 3, { &P, &V, &mu } );
    for ( size_t j = 0; j < R.N; ++j ) put3( R, j, f( E, vec3( P, j ), vec3( V, j ), mu( 0, j ) ) );
    c.out( 0, R );
  }

  // (year,month,day) -> JD  ,  JD -> (year,month,day)
  template <typename F> static void date_to_jd( Ctx const & c, F && f )
  {
    c.need( 3, 3 );
    Arr y = c.arr( 0 ), m = c.arr( 1 ), d = c.arr( 2 );
    Arr R = make_out( 1, { &y, &m, &d } );
    for ( size_t j = 0; j < R.N; ++j ) {
      double yy = y( 0, j ), mm = m( 0, j );
      check( yy == std::floor( yy ) && mm == std::floor( mm ), "year and month must be integers" );
      R.at( 0, j ) = f( static_cast<integer>( yy ), static_cast<integer>( mm ), d( 0, j ) );
    }
    c.out( 0, R );
  }

  template <typename F> static void jd_to_date( Ctx const & c, F && f )
  {
    c.need( 1, 1 );
    Arr JD = c.arr( 0 );
    Arr y = Arr::like( JD ), m = Arr::like( JD ), d = Arr::like( JD );
    for ( size_t j = 0; j < JD.N; ++j ) {
      integer yy, mm, dd;
      f( JD( 0, j ), yy, mm, dd );
      y.at( 0, j ) = yy;
      m.at( 0, j ) = mm;
      d.at( 0, j ) = dd;
    }
    c.out( 0, y );
    c.out( 1, m );
    c.out( 2, d );
  }

  template <typename F> static void sun_vec( Ctx const & c, F && f )
  {
    SunAnalytic const & S = c.obj<SunAnalytic>();
    c.need( 1, 1 );
    Arr t = c.arr( 0 );
    Arr R( 3, t.N );
    for ( size_t j = 0; j < t.N; ++j ) put3( R, j, f( S, t( 0, j ) ) );
    c.out( 0, R );
  }

  static Table const & table()
  {
    static Table const T = {
      // ---- Environment ------------------------------------------------------
      { "environment_defaults", S( []( Ctx & c ) { c.need( 0, 0 ); c.out( 0, environment_to_struct( Environment{} ) ); } ) },
      { "acceleration", S( []( Ctx & c ) {
          env_PVmu( c, []( Environment const & E, dvec3_t const & P, dvec3_t const & V, double mu ) { return E.acceleration( P, V, mu ); } );
        } ) },
      { "acceleration_rtn", S( []( Ctx & c ) {
          env_PVmu( c, []( Environment const & E, dvec3_t const & P, dvec3_t const & V, double mu ) { return E.acceleration_rtn( P, V, mu ); } );
        } ) },

      // ---- calendar ---------------------------------------------------------
      { "julian_date", S( []( Ctx & c ) {
          date_to_jd( c, []( integer y, integer m, double d ) { return AstroLib::julian_date( y, m, d ); } );
        } ) },
      { "modified_julian_date", S( []( Ctx & c ) {
          date_to_jd( c, []( integer y, integer m, double d ) { return AstroLib::modified_julian_date( y, m, d ); } );
        } ) },
      { "JD_to_date", S( []( Ctx & c ) {
          jd_to_date( c, []( double JD, integer & y, integer & m, integer & d ) { AstroLib::JD_to_date( JD, y, m, d ); } );
        } ) },
      { "MJD_to_date", S( []( Ctx & c ) {
          jd_to_date( c, []( double JD, integer & y, integer & m, integer & d ) { AstroLib::MJD_to_date( JD, y, m, d ); } );
        } ) },

      // ---- SunAnalytic --------------------------------------------------------
      { "sun_new", S( []( Ctx & c ) {
          c.need( 2, 2 );
          c.out( 0, Utils::mex_convert_ptr_to_mx<SunAnalytic>( new SunAnalytic( c.scalar( 0 ), c.scalar( 1 ) ) ) );
        } ) },
      { "sun_delete", O( []( Ctx & c ) {
          c.need( 0, 0 );
          mxArray const * h = c.prhs[1];
          Utils::mex_destroy_object<SunAnalytic>( h );
        } ) },
      { "sun_copy", O( []( Ctx & c ) {
          c.need( 0, 0 );
          c.out( 0, Utils::mex_convert_ptr_to_mx<SunAnalytic>( new SunAnalytic( c.obj<SunAnalytic>() ) ) );
        } ) },
      { "sun_epoch_days", O( []( Ctx & c ) { c.need( 0, 0 ); c.out_scalar( 0, c.obj<SunAnalytic>().epoch_days() ); } ) },
      { "sun_time_unit", O( []( Ctx & c ) { c.need( 0, 0 ); c.out_scalar( 0, c.obj<SunAnalytic>().time_unit() ); } ) },
      { "sun_direction", O( []( Ctx & c ) { sun_vec( c, []( SunAnalytic const & S, double t ) { return S.direction( t ); } ); } ) },
      { "sun_rate", O( []( Ctx & c ) { sun_vec( c, []( SunAnalytic const & S, double t ) { return S.rate( t ); } ); } ) },

      // ---- Earth magnetic field and J2000 elements ---------------------------
      { "earth_magnetic_field_dipole", S( []( Ctx & c ) {
          c.need( 1, 1 );
          Arr P = c.arr( 0, 3 );
          Arr R( 3, P.N );
          for ( size_t j = 0; j < P.N; ++j ) put3( R, j, earth_magnetic_field_dipole( vec3( P, j ) ) );
          c.out( 0, R );
        } ) },
      { "earth_keplerian_J2000", S( []( Ctx & c ) {
          c.need( 0, 0 );
          KOut o( Arr( 1, 1 ) );
          o.set( 0, earth_keplerian_J2000() );
          c.out( 0, o.to_mx() );
        } ) },
      { "moon_keplerian_J2000", S( []( Ctx & c ) {
          c.need( 0, 0 );
          KOut o( Arr( 1, 1 ) );
          o.set( 0, moon_keplerian_J2000() );
          c.out( 0, o.to_mx() );
        } ) },
      { "constant", S( []( Ctx & c ) {
          c.need( 1, 1 );
          string n = c.str( 0 );
          if ( n == "EarthMagneticMoment_Tm3" ) c.out_scalar( 0, EarthMagneticMoment_Tm3 );
          else if ( n == "Earth_M0_J2000_deg" ) c.out_scalar( 0, Earth_M0_J2000_deg );
          else if ( n == "Moon_M0_J2000_deg" ) c.out_scalar( 0, Moon_M0_J2000_deg );
          else fail( "unknown constant '" + n + "'" );
        } ) },
    };
    return T;
  }

}  // namespace AstroMex

extern "C" void mexFunction( int nlhs, mxArray * plhs[], int nrhs, mxArray const * prhs[] )
{
  AstroMex::dispatch( "AstroEnvironmentMexWrapper", AstroMex::table(), nlhs, plhs, nrhs, prhs );
}

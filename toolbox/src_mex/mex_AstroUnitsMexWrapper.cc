/****************************************************************************\
  Copyright (c) Enrico Bertolazzi 2016-2026
  All Rights Reserved.

  This program is distributed in the hope that it will be useful,
  but WITHOUT ANY WARRANTY; without even the implied warranty of
  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.
  See the file license.txt for more details.
\****************************************************************************/

//
// file: mex_AstroUnitsMexWrapper.cc
//
// MEX wrapper of include/Astro/Units.hxx and of the angle helpers of
// include/Astro.hh (see lib/AstroUnits.m):
//
//   x   = AstroUnitsMexWrapper( 'constant', name )
//   S   = AstroUnitsMexWrapper( 'constants' )         struct with all the constants
//   y   = AstroUnitsMexWrapper( 'UA_to_km', x )       conversions, angles ...
//

#include "AstroMex.hh"

namespace AstroMex {

#define U_CONST( NAME ) { #NAME, AstroLib::NAME }

  static std::vector<std::pair<char const *, double>> const & constants()
  {
    static std::vector<std::pair<char const *, double>> const C = {
      U_CONST( one_UA_to_km ),
      U_CONST( one_DAY_to_second ),
      U_CONST( one_km_to_UA ),
      U_CONST( one_m_to_UA ),
      U_CONST( one_second_to_DAY ),
      U_CONST( oneNewton_to_kg_UA_DAY2 ),
      U_CONST( gravity_kg_m_s2 ),
      U_CONST( gravity_kg_UA_DAY2 ),
      U_CONST( muSun_km3s2 ),
      U_CONST( muSun_UA3DAY2 ),
      U_CONST( km3s2_to_UA3DAY2 ),
      U_CONST( UA3DAY2_to_km3s2 ),
      U_CONST( km3s2_to_km3DAY2 ),
      U_CONST( massSun_kg ),
      U_CONST( radiusSun_km ),
      U_CONST( radiusSun_UA ),
      U_CONST( massEarth_kg ),
      U_CONST( radiusEarth_km ),
      U_CONST( radiusEarth_UA ),
      U_CONST( muEarth_km3s2 ),
      U_CONST( muEarth_km3DAY2 ),
      U_CONST( muEarth_UA3DAY2 ),
      U_CONST( J2Earth ),
      U_CONST( massMoon_kg ),
      U_CONST( radiusMoon_km ),
      U_CONST( radiusMoon_UA ),
      U_CONST( muMoon_m3s2 ),
      U_CONST( muMoon_km3s2 ),
      U_CONST( muMoon_UA3DAY2 ),
      U_CONST( J2000_JD ),
      U_CONST( J2000_MJD ),
    };
    return C;
  }

  static Table const & table()
  {
    static Table const T = {
      { "constant", S( []( Ctx & c ) {
          c.need( 1, 1 );
          string n = c.str( 0 );
          for ( auto const & kv : constants() )
            if ( n == kv.first ) {
              c.out_scalar( 0, kv.second );
              return;
            }
          fail( "unknown constant '" + n + "'" );
        } ) },
      { "constants", S( []( Ctx & c ) {
          c.need( 0, 0 );
          StructOut s;
          for ( auto const & kv : constants() ) s.add( kv.first, kv.second );
          c.out( 0, s.get() );
        } ) },
      { "constant_names", S( []( Ctx & c ) {
          c.need( 0, 0 );
          auto const & C = constants();
          mxArray * cell = mxCreateCellMatrix( static_cast<mwSize>( C.size() ), 1 );
          for ( size_t k = 0; k < C.size(); ++k ) mxSetCell( cell, static_cast<mwIndex>( k ), mxCreateString( C[k].first ) );
          c.out( 0, cell );
        } ) },
      { "UA_to_km", S( []( Ctx & c ) { map1( c, []( double x ) { return AstroLib::UA_to_km( x ); } ); } ) },
      { "UA_by_DAY_to_km_by_s", S( []( Ctx & c ) { map1( c, []( double x ) { return AstroLib::UA_by_DAY_to_km_by_s( x ); } ); } ) },
      { "UA_by_DAY2_to_km_by_s2", S( []( Ctx & c ) { map1( c, []( double x ) { return AstroLib::UA_by_DAY2_to_km_by_s2( x ); } ); } ) },
      { "UA_by_DAY3_to_km_by_s3", S( []( Ctx & c ) { map1( c, []( double x ) { return AstroLib::UA_by_DAY3_to_km_by_s3( x ); } ); } ) },
      { "degrees_to_radiants", S( []( Ctx & c ) { map1( c, []( double x ) { return AstroLib::degrees_to_radiants( x ); } ); } ) },
      { "radiants_to_degrees", S( []( Ctx & c ) { map1( c, []( double x ) { return AstroLib::radiants_to_degrees( x ); } ); } ) },
      { "angle_in_range", S( []( Ctx & c ) {
          map1( c, []( double x ) { AstroLib::angle_in_range( x ); return x; } );
        } ) },
      { "angle_in_range_symm", S( []( Ctx & c ) {
          map1( c, []( double x ) { AstroLib::angle_in_range_symm( x ); return x; } );
        } ) },
    };
    return T;
  }

}  // namespace AstroMex

extern "C" void mexFunction( int nlhs, mxArray * plhs[], int nrhs, mxArray const * prhs[] )
{
  AstroMex::dispatch( "AstroUnitsMexWrapper", AstroMex::table(), nlhs, plhs, nrhs, prhs );
}

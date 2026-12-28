/****************************************************************************\
  Copyright (c) Enrico Bertolazzi 2016-2026
  All Rights Reserved.

  This program is distributed in the hope that it will be useful,
  but WITHOUT ANY WARRANTY; without even the implied warranty of
  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.
  See the file license.txt for more details.
\****************************************************************************/

//
// file: mex_AstroRocketMexWrapper.cc
//
// MEX wrapper of include/Astro/Rocket.hxx (see lib/AstroRocket.m):
//
//   res = AstroRocketMexWrapper( 'odeXYZ', Thrust, m, mu, Z )
//   res = AstroRocketMexWrapper( 'odeEQ',  Thrust, m, mu, Z [, retrograde] )
//
// Thrust = (Thrust_r,Thrust_t,Thrust_n) is 3 x N, Z and res are 6 x N.
//

#include "AstroMex.hh"

namespace AstroMex {

  static Table const & table()
  {
    static Table const T = {
      { "odeXYZ", S( []( Ctx & c ) {
          c.need( 4, 4 );
          Arr Th = c.arr( 0, 3 ), m = c.arr( 1 ), mu = c.arr( 2 ), Z = c.arr( 3, 6 );
          Arr R  = make_out( 6, { &Th, &m, &mu, &Z } );
          for ( size_t j = 0; j < R.N; ++j ) {
            real_type z[6];
            for ( size_t k = 0; k < 6; ++k ) z[k] = Z( k, j );
            odeXYZ( Th( 0, j ), Th( 1, j ), Th( 2, j ), m( 0, j ), mu( 0, j ), z, R.col( j ) );
          }
          c.out( 0, R );
        } ) },
      { "odeEQ", S( []( Ctx & c ) {
          c.need( 4, 5 );
          Arr  Th = c.arr( 0, 3 ), m = c.arr( 1 ), mu = c.arr( 2 ), Z = c.arr( 3, 6 );
          bool retro = c.nargs() > 4 ? c.flag( 4 ) : false;
          Arr  R  = make_out( 6, { &Th, &m, &mu, &Z } );
          for ( size_t j = 0; j < R.N; ++j ) {
            real_type z[6];
            for ( size_t k = 0; k < 6; ++k ) z[k] = Z( k, j );
            odeEQ( Th( 0, j ), Th( 1, j ), Th( 2, j ), m( 0, j ), mu( 0, j ), z, R.col( j ), retro );
          }
          c.out( 0, R );
        } ) },
    };
    return T;
  }

}  // namespace AstroMex

extern "C" void mexFunction( int nlhs, mxArray * plhs[], int nrhs, mxArray const * prhs[] )
{
  AstroMex::dispatch( "AstroRocketMexWrapper", AstroMex::table(), nlhs, plhs, nrhs, prhs );
}

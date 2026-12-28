/****************************************************************************\
  Copyright (c) Enrico Bertolazzi 2016-2026
  All Rights Reserved.

  This program is distributed in the hope that it will be useful,
  but WITHOUT ANY WARRANTY; without even the implied warranty of
  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.
  See the file license.txt for more details.
\****************************************************************************/

//
// file: mex_AstroTransferMexWrapper.cc
//
// MEX wrapper of the transfer functions of include/Astro.hh: Lambert
// problem, minimum DeltaV transfers, check_EQ_for_consistency, D_SH_similarity
// (see lib/AstroTransfer.m):
//
//   res = AstroTransferMexWrapper( 'command', ... )
//
// The Astro objects are passed with their object handle (Astro.obj_handle()).
// The lists of trips (minimum_DeltaV_trip) and of minima (DV_collect) are
// returned as structs of arrays (one column per trip).
//

#include "AstroMex.hh"

namespace AstroMex {

  static Astro const & astro_arg( Ctx const & c, int k )
  { return *Utils::mex_convert_mx_to_ptr<Astro>( c.arg( k ) ); }

  // struct of arrays with the trips: t_begin,t_end,P1,V1,W1,P2,V2,W2,DeltaV1,DeltaV2,DeltaV
  static mxArray * trips_to_struct( std::vector<minimum_DeltaV_trip> const & trips )
  {
    size_t N = trips.size();
    Arr tb( 1, N ), te( 1, N ), P1( 3, N ), V1( 3, N ), W1( 3, N ), P2( 3, N ), V2( 3, N ), W2( 3, N ), D1( 1, N ), D2( 1, N ), D( 1, N );
    for ( size_t j = 0; j < N; ++j ) {
      minimum_DeltaV_trip const & t = trips[j];
      tb.at( 0, j ) = t.t_begin;
      te.at( 0, j ) = t.t_end;
      put3( P1, j, t.P1 );
      put3( V1, j, t.V1 );
      put3( W1, j, t.W1 );
      put3( P2, j, t.P2 );
      put3( V2, j, t.V2 );
      put3( W2, j, t.W2 );
      D1.at( 0, j ) = t.DeltaV1;
      D2.at( 0, j ) = t.DeltaV2;
      D.at( 0, j )  = t.DeltaV();
    }
    StructOut s;
    s.add( "t_begin", tb );
    s.add( "t_end", te );
    s.add( "P1", P1 );
    s.add( "V1", V1 );
    s.add( "W1", W1 );
    s.add( "P2", P2 );
    s.add( "V2", V2 );
    s.add( "W2", W2 );
    s.add( "DeltaV1", D1 );
    s.add( "DeltaV2", D2 );
    s.add( "DeltaV", D );
    return s.get();
  }

  // struct of arrays with the minima: DV, L_from, L_to
  static mxArray * collect_to_struct( std::vector<DV_collect> const & v )
  {
    size_t N = v.size();
    Arr DV( 1, N ), Lf( 1, N ), Lt( 1, N );
    for ( size_t j = 0; j < N; ++j ) {
      DV.at( 0, j ) = v[j].DV;
      Lf.at( 0, j ) = v[j].L_from;
      Lt.at( 0, j ) = v[j].L_to;
    }
    StructOut s;
    s.add( "DV", DV );
    s.add( "L_from", Lf );
    s.add( "L_to", Lt );
    return s.get();
  }

  // [V1,V2,flag] = Lambert(R1,R2,tf,m,muC)
  template <typename F> static void lambert_cmd( Ctx const & c, F && f )
  {
    c.need( 5, 5 );
    Arr R1 = c.arr( 0, 3 ), R2 = c.arr( 1, 3 ), tf = c.arr( 2 ), m = c.arr( 3 ), mu = c.arr( 4 );
    Arr V1 = make_out( 3, { &R1, &R2, &tf, &m, &mu } );
    Arr V2( 3, V1.N );
    Arr flag( 1, V1.N );
    for ( size_t j = 0; j < V1.N; ++j ) {
      double mm = m( 0, j );
      check( mm == std::floor( mm ), "the number of revolutions must be an integer" );
      dvec3_t v1 = dvec3_t::Zero(), v2 = dvec3_t::Zero();
      integer r = f( vec3( R1, j ), vec3( R2, j ), tf( 0, j ), static_cast<integer>( mm ), mu( 0, j ), v1, v2 );
      put3( V1, j, v1 );
      put3( V2, j, v2 );
      flag.at( 0, j ) = r;
    }
    c.out( 0, V1 );
    c.out( 1, V2 );
    c.out( 2, flag );
  }

  static Table const & table()
  {
    static Table const T = {
      { "Lambert", S( []( Ctx & c ) {
          lambert_cmd( c, []( dvec3_t const & R1, dvec3_t const & R2, double tf, integer m, double mu, dvec3_t & V1, dvec3_t & V2 ) {
            return AstroLib::Lambert( R1, R2, tf, m, mu, V1, V2 );
          } );
        } ) },
      { "Lambert_Lancaster_Blanchard", S( []( Ctx & c ) {
          lambert_cmd( c, []( dvec3_t const & R1, dvec3_t const & R2, double tf, integer m, double mu, dvec3_t & V1, dvec3_t & V2 ) {
            return AstroLib::Lambert_Lancaster_Blanchard( R1, R2, tf, m, mu, V1, V2 );
          } );
        } ) },
      // [dmin,dmax] = Lambert_minmax_distances(r1vec,r2vec,dth,a,V1,V2,m,muC)  (r1,r2 are the norms)
      { "Lambert_minmax_distances", S( []( Ctx & c ) {
          c.need( 8, 8 );
          Arr R1 = c.arr( 0, 3 ), R2 = c.arr( 1, 3 ), dth = c.arr( 2 ), a = c.arr( 3 ), V1 = c.arr( 4, 3 ), V2 = c.arr( 5, 3 ), m = c.arr( 6 ),
              mu = c.arr( 7 );
          Arr dmin = make_out( 1, { &R1, &R2, &dth, &a, &V1, &V2, &m, &mu } );
          Arr dmax = Arr::like( dmin );
          for ( size_t j = 0; j < dmin.N; ++j ) {
            dvec3_t   r1 = vec3( R1, j ), r2 = vec3( R2, j );
            real_type lo, hi;
            AstroLib::Lambert_minmax_distances(
              r1, r1.norm(), r2, r2.norm(), dth( 0, j ), a( 0, j ), vec3( V1, j ), vec3( V2, j ), static_cast<integer>( m( 0, j ) ), mu( 0, j ), lo,
              hi );
            dmin.at( 0, j ) = lo;
            dmax.at( 0, j ) = hi;
          }
          c.out( 0, dmin );
          c.out( 1, dmax );
        } ) },
      // [DV,DeltaV1,DeltaV2,extra] = minimum_DeltaV(mu,R1,V1,R2,V2)
      { "minimum_DeltaV", S( []( Ctx & c ) {
          c.need( 5, 5 );
          Arr mu = c.arr( 0 ), R1 = c.arr( 1, 3 ), V1 = c.arr( 2, 3 ), R2 = c.arr( 3, 3 ), V2 = c.arr( 4, 3 );
          Arr DV = make_out( 1, { &mu, &R1, &V1, &R2, &V2 } );
          Arr D1 = Arr::like( DV ), D2 = Arr::like( DV ), lp = Arr::like( DV ), lb = Arr::like( DV ), tt = Arr::like( DV ), per = Arr::like( DV );
          Arr W1( 3, DV.N ), W2( 3, DV.N );
          for ( size_t j = 0; j < DV.N; ++j ) {
            real_type            d1 = std::nan( "" ), d2 = std::nan( "" );
            minimum_DeltaV_extra ex;
            DV.at( 0, j ) = AstroLib::minimum_DeltaV( mu( 0, j ), vec3( R1, j ), vec3( V1, j ), vec3( R2, j ), vec3( V2, j ), d1, d2, &ex );
            D1.at( 0, j ) = d1;
            D2.at( 0, j ) = d2;
            lp.at( 0, j ) = ex.long_path ? 1 : 0;
            lb.at( 0, j ) = ex.left_branch ? 1 : 0;
            tt.at( 0, j ) = ex.optimal_travel_time;
            per.at( 0, j ) = ex.period;
            put3( W1, j, ex.W1 );
            put3( W2, j, ex.W2 );
          }
          c.out( 0, DV );
          c.out( 1, D1 );
          c.out( 2, D2 );
          if ( c.nlhs > 3 ) {
            StructOut s;
            s.add( "long_path", lp.to_mx_logical() );
            s.add( "left_branch", lb.to_mx_logical() );
            s.add( "optimal_travel_time", tt );
            s.add( "period", per );
            s.add( "W1", W1 );
            s.add( "W2", W2 );
            c.out( 3, s.get() );
          }
        } ) },
      // [DV,DeltaV1,DeltaV2] = minimum_DeltaV2(mu,R1,V1,R2,V2)
      { "minimum_DeltaV2", S( []( Ctx & c ) {
          c.need( 5, 5 );
          Arr mu = c.arr( 0 ), R1 = c.arr( 1, 3 ), V1 = c.arr( 2, 3 ), R2 = c.arr( 3, 3 ), V2 = c.arr( 4, 3 );
          Arr DV = make_out( 1, { &mu, &R1, &V1, &R2, &V2 } );
          Arr D1 = Arr::like( DV ), D2 = Arr::like( DV );
          for ( size_t j = 0; j < DV.N; ++j ) {
            real_type d1 = std::nan( "" ), d2 = std::nan( "" );
            DV.at( 0, j ) = AstroLib::minimum_DeltaV2( mu( 0, j ), vec3( R1, j ), vec3( V1, j ), vec3( R2, j ), vec3( V2, j ), d1, d2 );
            D1.at( 0, j ) = d1;
            D2.at( 0, j ) = d2;
          }
          c.out( 0, DV );
          c.out( 1, D1 );
          c.out( 2, D2 );
        } ) },
      // trips = minimum_DeltaV_trips(who,t_begin,t_end,delta_t,from,to,max_accepted_DV,day_tolerance,day_equal,max_subiter)
      { "minimum_DeltaV_trips", S( []( Ctx & c ) {
          c.need( 10, 10 );
          std::vector<minimum_DeltaV_trip> trips;
          AstroLib::minimum_DeltaV(
            c.integer_arg( 0 ), c.scalar( 1 ), c.scalar( 2 ), c.scalar( 3 ), astro_arg( c, 4 ), astro_arg( c, 5 ), trips, c.scalar( 6 ), c.scalar( 7 ),
            c.scalar( 8 ), c.integer_arg( 9 ) );
          c.out( 0, trips_to_struct( trips ) );
        } ) },
      // M = global_minimum_DeltaV(from,to,TABLE_SIZE,HJ_max_iter)
      { "global_minimum_DeltaV", S( []( Ctx & c ) {
          c.need( 4, 4 );
          std::vector<DV_collect> v;
          AstroLib::global_minimum_DeltaV( astro_arg( c, 0 ), astro_arg( c, 1 ), v, c.integer_arg( 2 ), c.integer_arg( 3 ), nullptr );
          c.out( 0, collect_to_struct( v ) );
        } ) },
      { "global_minimum_DeltaV2", S( []( Ctx & c ) {
          c.need( 4, 4 );
          std::vector<DV_collect> v;
          AstroLib::global_minimum_DeltaV2( astro_arg( c, 0 ), astro_arg( c, 1 ), v, c.integer_arg( 2 ), c.integer_arg( 3 ), nullptr );
          c.out( 0, collect_to_struct( v ) );
        } ) },
      // trips = global_minimum_DeltaV_trips(from,to,t_begin,t_end,t_tolerance,max_accepted_DV,TABLE_SIZE,HJ_max_iter)
      { "global_minimum_DeltaV_trips", S( []( Ctx & c ) {
          c.need( 8, 8 );
          std::vector<minimum_DeltaV_trip> trips;
          AstroLib::global_minimum_DeltaV(
            astro_arg( c, 0 ), astro_arg( c, 1 ), c.scalar( 2 ), c.scalar( 3 ), c.scalar( 4 ), c.scalar( 5 ), c.integer_arg( 6 ), c.integer_arg( 7 ),
            trips, nullptr );
          c.out( 0, trips_to_struct( trips ) );
        } ) },
      { "global_minimum_DeltaV2_trips", S( []( Ctx & c ) {
          c.need( 8, 8 );
          std::vector<minimum_DeltaV_trip> trips;
          AstroLib::global_minimum_DeltaV2(
            astro_arg( c, 0 ), astro_arg( c, 1 ), c.scalar( 2 ), c.scalar( 3 ), c.scalar( 4 ), c.scalar( 5 ), c.integer_arg( 6 ), c.integer_arg( 7 ),
            trips, nullptr );
          c.out( 0, trips_to_struct( trips ) );
        } ) },
      { "D_SH_similarity", S( []( Ctx & c ) {
          c.need( 2, 2 );
          c.out_scalar( 0, AstroLib::D_SH_similarity( astro_arg( c, 0 ), astro_arg( c, 1 ) ) );
        } ) },
      // ok = check_EQ_for_consistency(EQ,L)
      { "check_EQ_for_consistency", S( []( Ctx & c ) {
          c.need( 2, 2 );
          EQArr E = EQArr::read( c.arg( 0 ) );
          Arr   L = c.arr( 1 );
          Arr   R = make_out( 1, E.list( { &L } ) );
          for ( size_t j = 0; j < R.N; ++j ) R.at( 0, j ) = AstroLib::check_EQ_for_consistency( E.at( j ), L( 0, j ) ) ? 1 : 0;
          c.out( 0, R.to_mx_logical() );
        } ) },
    };
    return T;
  }

}  // namespace AstroMex

extern "C" void mexFunction( int nlhs, mxArray * plhs[], int nrhs, mxArray const * prhs[] )
{
  AstroMex::dispatch( "AstroTransferMexWrapper", AstroMex::table(), nlhs, plhs, nrhs, prhs );
}

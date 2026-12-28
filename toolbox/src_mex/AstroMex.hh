/****************************************************************************\
  Copyright (c) Enrico Bertolazzi 2016-2026
  All Rights Reserved.

  This program is distributed in the hope that it will be useful,
  but WITHOUT ANY WARRANTY; without even the implied warranty of
  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.
  See the file license.txt for more details.
\****************************************************************************/

//
// file: AstroMex.hh
//
// Helpers shared by the MEX wrappers of the Astro toolbox:
//
//  - Arr      numeric argument/result, `rows` x N column-major (N items, with
//             broadcasting of the items of length 1);
//  - EQArr, KArr, QArr   Equinoctial/Keplerian/Quaternionic structs whose
//             fields are scalars or vectors (struct of arrays);
//  - Ctx      the arguments of one MEX call;
//  - dispatch the table  command string -> function (as in the Splines toolbox).
//

#pragma once

#ifndef ASTRO_MEX_dot_HH
#define ASTRO_MEX_dot_HH

#include "Astro.hh"
#include "Utils_mex.hh"

#include <cstdint>
#include <functional>
#include <sstream>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <vector>

namespace AstroMex {

  using namespace AstroLib;
  using std::size_t;
  using std::string;

  [[noreturn]] inline void fail( string const & msg ) { throw std::runtime_error( msg ); }
  inline void check( bool ok, string const & msg ) { if ( !ok ) fail( msg ); }

  // ==========================================================================
  // Arr
  // ==========================================================================

  //!
  //! `rows` x `N` matrix of doubles (column-major).  A numeric MATLAB argument
  //! is read with Arr::read(); for `rows == 1` any shape is accepted and
  //! remembered, so that a result computed from it has the same shape.
  //!
  class Arr {
  public:
    size_t              rows{1};
    size_t              N{1};
    mwSize              shape_r{1};
    mwSize              shape_c{1};
    std::vector<double> v;

    Arr() : v( 1, 0.0 ) {}
    Arr( size_t r, size_t n ) : rows( r ), N( n ), shape_r( 1 ), shape_c( static_cast<mwSize>( n ) ), v( r * n, 0.0 ) {}

    //! result with `r` rows and the same number of items (and shape) of `a`
    static Arr like( Arr const & a, size_t r = 1 )
    {
      Arr res( r, a.N );
      res.shape_r = a.shape_r;
      res.shape_c = a.shape_c;
      return res;
    }

    double operator()( size_t r, size_t j ) const { return v[r + rows * ( N == 1 ? 0 : j )]; }
    double & at( size_t r, size_t j ) { return v[r + rows * j]; }
    double * col( size_t j ) { return &v[rows * j]; }

    //! the only element of a 1x1 array
    double scalar() const
    {
      check( rows == 1 && N == 1, "a scalar was expected" );
      return v[0];
    }

    //!
    //! Read a numeric (double, single, integer or logical) real array as
    //! `rows` x N.  For `rows > 1` the array must have `rows` rows (or exactly
    //! `rows` elements, in any orientation) unless `any_dims` is true.
    //!
    static Arr read( mxArray const * mx, size_t rows, char const * what, bool any_dims = false )
    {
      check( mx != nullptr, string( what ) + ": missing argument" );
      check(
        mxIsNumeric( mx ) || mxIsLogical( mx ),
        string( what ) + ": expected a numeric array, found class " + mxGetClassName( mx ) );
      check( !mxIsComplex( mx ) && !mxIsSparse( mx ), string( what ) + ": complex or sparse arrays are not supported" );
      size_t const n = mxGetNumberOfElements( mx );
      check( n > 0, string( what ) + ": empty array" );
      check( n % rows == 0, string( what ) + ": the number of elements must be a multiple of " + std::to_string( rows ) );
      if ( rows > 1 && !any_dims && n != rows )
        check( mxGetM( mx ) == rows, string( what ) + ": expected an array with " + std::to_string( rows ) + " rows" );
      Arr res( rows, n / rows );
      if ( rows == 1 )
      {
        mwSize const nd = mxGetNumberOfDimensions( mx );
        res.shape_r     = mxGetDimensions( mx )[0];
        res.shape_c     = static_cast<mwSize>( n ) / res.shape_r;
        (void) nd;
      }
      void const * p = mxGetData( mx );
      switch ( mxGetClassID( mx ) )
      {
      case mxDOUBLE_CLASS: std::copy_n( static_cast<double const *>( p ), n, res.v.begin() ); break;
#define ASTRO_MEX_CONVERT( CLASS, TYPE )                                       \
  case CLASS:                                                                  \
    for ( size_t k = 0; k < n; ++k ) res.v[k] = static_cast<double>( static_cast<TYPE const *>( p )[k] ); \
    break;
        ASTRO_MEX_CONVERT( mxSINGLE_CLASS, float )
        ASTRO_MEX_CONVERT( mxLOGICAL_CLASS, mxLogical )
        ASTRO_MEX_CONVERT( mxINT8_CLASS, int8_T )
        ASTRO_MEX_CONVERT( mxUINT8_CLASS, uint8_T )
        ASTRO_MEX_CONVERT( mxINT16_CLASS, int16_T )
        ASTRO_MEX_CONVERT( mxUINT16_CLASS, uint16_T )
        ASTRO_MEX_CONVERT( mxINT32_CLASS, int32_T )
        ASTRO_MEX_CONVERT( mxUINT32_CLASS, uint32_T )
        ASTRO_MEX_CONVERT( mxINT64_CLASS, int64_T )
        ASTRO_MEX_CONVERT( mxUINT64_CLASS, uint64_T )
#undef ASTRO_MEX_CONVERT
      default: fail( string( what ) + ": unsupported class " + mxGetClassName( mx ) );
      }
      return res;
    }

    //! rows x N MATLAB matrix (`rows == 1`: the remembered shape if it fits)
    mxArray * to_mx() const
    {
      mxArray * out;
      if ( rows == 1 )
      {
        if ( static_cast<size_t>( shape_r ) * static_cast<size_t>( shape_c ) == N )
          out = mxCreateDoubleMatrix( shape_r, shape_c, mxREAL );
        else
          out = mxCreateDoubleMatrix( 1, static_cast<mwSize>( N ), mxREAL );
      }
      else
        out = mxCreateDoubleMatrix( static_cast<mwSize>( rows ), static_cast<mwSize>( N ), mxREAL );
      std::copy( v.begin(), v.end(), mxGetPr( out ) );
      return out;
    }

    //! nr x nc (N == 1) or nr x nc x N MATLAB array (the Arr must have nr*nc rows, column-major items)
    mxArray * to_mx_matrix( size_t nr, size_t nc ) const
    {
      mwSize const dims[3] = { static_cast<mwSize>( nr ), static_cast<mwSize>( nc ), static_cast<mwSize>( N ) };
      mxArray *    out     = mxCreateNumericArray( N == 1 ? 2 : 3, dims, mxDOUBLE_CLASS, mxREAL );
      std::copy( v.begin(), v.end(), mxGetPr( out ) );
      return out;
    }
    //! 3 x 3 (N == 1) or 3 x 3 x N MATLAB array (the Arr must have 9 rows)
    mxArray * to_mx_3x3() const { return to_mx_matrix( 3, 3 ); }

    //! logical array with the same shape rules of to_mx()
    mxArray * to_mx_logical() const
    {
      mxArray * out = ( static_cast<size_t>( shape_r ) * static_cast<size_t>( shape_c ) == N )
                        ? mxCreateLogicalMatrix( shape_r, shape_c )
                        : mxCreateLogicalMatrix( 1, static_cast<mwSize>( N ) );
      mxLogical * p = mxGetLogicals( out );
      for ( size_t k = 0; k < N; ++k ) p[k] = v[k] != 0;
      return out;
    }
  };

  //! number of items of the arguments, with broadcasting of the ones of length 1
  inline size_t bcast( std::vector<Arr const *> const & args )
  {
    size_t N = 1;
    for ( Arr const * a : args )
      if ( a->N != 1 )
      {
        check( N == 1 || N == a->N, "the arguments have different lengths (" + std::to_string( N ) + " and " + std::to_string( a->N ) + ")" );
        N = a->N;
      }
    return N;
  }

  //! result of `rows` rows and the number of items of the arguments (shape of the first non scalar one)
  inline Arr make_out( size_t rows, std::vector<Arr const *> const & args )
  {
    size_t N = bcast( args );
    Arr    res( rows, N );
    for ( Arr const * a : args )
      if ( a->N == N )
      {
        res.shape_r = a->shape_r;
        res.shape_c = a->shape_c;
        break;
      }
    return res;
  }

  // ==========================================================================
  // structs
  // ==========================================================================

  //! field `name` of a struct (scalar or vector of values), see Arr::read()
  inline Arr field( mxArray const * s, char const * name, size_t rows = 1, bool required = true, double def = 0 )
  {
    check( s != nullptr && mxIsStruct( s ) && mxGetNumberOfElements( s ) == 1, "a scalar struct was expected" );
    mxArray const * f = mxGetField( s, 0, name );
    if ( f == nullptr )
    {
      check( !required, string( "the struct has no field '" ) + name + "'" );
      Arr a( rows, 1 );
      std::fill( a.v.begin(), a.v.end(), def );
      return a;
    }
    return Arr::read( f, rows, name );
  }

  //! builds a scalar MATLAB struct
  class StructOut {
    mxArray * m_s;
  public:
    StructOut() : m_s( mxCreateStructMatrix( 1, 1, 0, nullptr ) ) {}
    void add( char const * name, mxArray * value )
    {
      mxAddField( m_s, name );
      mxSetField( m_s, 0, name, value );
    }
    void add( char const * name, Arr const & a ) { add( name, a.to_mx() ); }
    void add( char const * name, double x ) { add( name, mxCreateDoubleScalar( x ) ); }
    mxArray * get() { return m_s; }
  };

  // --- Equinoctial -----------------------------------------------------------
  struct EQArr {
    Arr    p, f, g, h, k, r;
    size_t N{1};
    //! struct with fields p,f,g,h,k (and retrograde, default false)
    static EQArr read( mxArray const * s )
    {
      EQArr q;
      q.p = field( s, "p" );
      q.f = field( s, "f" );
      q.g = field( s, "g" );
      q.h = field( s, "h" );
      q.k = field( s, "k" );
      q.r = field( s, "retrograde", 1, false, 0 );
      q.N = bcast( { &q.p, &q.f, &q.g, &q.h, &q.k, &q.r } );
      return q;
    }
    //! pointers to the fields (and to `extra`), for bcast() and make_out()
    std::vector<Arr const *> list( std::vector<Arr const *> extra = {} ) const
    {
      extra.insert( extra.end(), { &p, &f, &g, &h, &k, &r } );
      return extra;
    }
    Equinoctial at( size_t j ) const { return Equinoctial{ p( 0, j ), f( 0, j ), g( 0, j ), h( 0, j ), k( 0, j ), r( 0, j ) != 0 }; }
  };

  struct EQOut {
    Arr p, f, g, h, k, r;
    explicit EQOut( Arr const & shape )
    : p( Arr::like( shape ) ), f( Arr::like( shape ) ), g( Arr::like( shape ) ), h( Arr::like( shape ) ), k( Arr::like( shape ) ), r( Arr::like( shape ) )
    {}
    void set( size_t j, Equinoctial const & E )
    {
      p.at( 0, j ) = E.p;
      f.at( 0, j ) = E.f;
      g.at( 0, j ) = E.g;
      h.at( 0, j ) = E.h;
      k.at( 0, j ) = E.k;
      r.at( 0, j ) = E.retrograde ? 1 : 0;
    }
    mxArray * to_mx()
    {
      StructOut s;
      s.add( "p", p );
      s.add( "f", f );
      s.add( "g", g );
      s.add( "h", h );
      s.add( "k", k );
      s.add( "retrograde", r.to_mx_logical() );
      return s.get();
    }
  };

  // --- Keplerian -------------------------------------------------------------
  struct KArr {
    Arr    a, e, i, Omega, omega;
    size_t N{1};
    static KArr read( mxArray const * s )
    {
      KArr q;
      q.a     = field( s, "a" );
      q.e     = field( s, "e" );
      q.i     = field( s, "i" );
      q.Omega = field( s, "Omega" );
      q.omega = field( s, "omega" );
      q.N     = bcast( { &q.a, &q.e, &q.i, &q.Omega, &q.omega } );
      return q;
    }
    std::vector<Arr const *> list( std::vector<Arr const *> extra = {} ) const
    {
      extra.insert( extra.end(), { &a, &e, &i, &Omega, &omega } );
      return extra;
    }
    Keplerian at( size_t j ) const { return Keplerian{ a( 0, j ), e( 0, j ), i( 0, j ), Omega( 0, j ), omega( 0, j ) }; }
  };

  struct KOut {
    Arr a, e, i, Omega, omega;
    explicit KOut( Arr const & shape )
    : a( Arr::like( shape ) ), e( Arr::like( shape ) ), i( Arr::like( shape ) ), Omega( Arr::like( shape ) ), omega( Arr::like( shape ) )
    {}
    void set( size_t j, Keplerian const & K )
    {
      a.at( 0, j )     = K.a;
      e.at( 0, j )     = K.e;
      i.at( 0, j )     = K.i;
      Omega.at( 0, j ) = K.Omega;
      omega.at( 0, j ) = K.omega;
    }
    mxArray * to_mx()
    {
      StructOut s;
      s.add( "a", a );
      s.add( "e", e );
      s.add( "i", i );
      s.add( "Omega", Omega );
      s.add( "omega", omega );
      return s.get();
    }
  };

  // --- Quaternionic ----------------------------------------------------------
  struct QArr {
    Arr    p, f, g, q0, q1, q2, q3, theta;
    size_t N{1};
    static QArr read( mxArray const * s )
    {
      QArr q;
      q.p     = field( s, "p" );
      q.f     = field( s, "f" );
      q.g     = field( s, "g" );
      q.q0    = field( s, "q0" );
      q.q1    = field( s, "q1" );
      q.q2    = field( s, "q2" );
      q.q3    = field( s, "q3" );
      q.theta = field( s, "theta" );
      q.N     = bcast( { &q.p, &q.f, &q.g, &q.q0, &q.q1, &q.q2, &q.q3, &q.theta } );
      return q;
    }
    std::vector<Arr const *> list( std::vector<Arr const *> extra = {} ) const
    {
      extra.insert( extra.end(), { &p, &f, &g, &q0, &q1, &q2, &q3, &theta } );
      return extra;
    }
    Quaternionic at( size_t j ) const
    { return Quaternionic{ p( 0, j ), f( 0, j ), g( 0, j ), q0( 0, j ), q1( 0, j ), q2( 0, j ), q3( 0, j ), theta( 0, j ) }; }
  };

  struct QOut {
    Arr p, f, g, q0, q1, q2, q3, theta;
    explicit QOut( Arr const & shape )
    : p( Arr::like( shape ) )
    , f( Arr::like( shape ) )
    , g( Arr::like( shape ) )
    , q0( Arr::like( shape ) )
    , q1( Arr::like( shape ) )
    , q2( Arr::like( shape ) )
    , q3( Arr::like( shape ) )
    , theta( Arr::like( shape ) )
    {}
    void set( size_t j, Quaternionic const & Q )
    {
      p.at( 0, j )     = Q.p;
      f.at( 0, j )     = Q.f;
      g.at( 0, j )     = Q.g;
      q0.at( 0, j )    = Q.q0;
      q1.at( 0, j )    = Q.q1;
      q2.at( 0, j )    = Q.q2;
      q3.at( 0, j )    = Q.q3;
      theta.at( 0, j ) = Q.theta;
    }
    mxArray * to_mx()
    {
      StructOut s;
      s.add( "p", p );
      s.add( "f", f );
      s.add( "g", g );
      s.add( "q0", q0 );
      s.add( "q1", q1 );
      s.add( "q2", q2 );
      s.add( "q3", q3 );
      s.add( "theta", theta );
      return s.get();
    }
  };

  // --- Eigen <-> Arr ---------------------------------------------------------
  inline dvec3_t vec3( Arr const & a, size_t j )
  { return dvec3_t( a( 0, j ), a( 1, j ), a( 2, j ) ); }
  inline void put3( Arr & a, size_t j, dvec3_t const & x )
  {
    a.at( 0, j ) = x.coeff( 0 );
    a.at( 1, j ) = x.coeff( 1 );
    a.at( 2, j ) = x.coeff( 2 );
  }

  // ==========================================================================
  // call context and dispatcher
  // ==========================================================================

  //! arguments of one call: `arg(k)` is the k-th argument after the command (and the object handle)
  struct Ctx {
    int                 nlhs;
    mxArray **          plhs;
    int                 nrhs;
    mxArray const **    prhs;
    int                 base;  // index in prhs of the first user argument
    string              cmd;
    string              wrapper;

    int nargs() const { return nrhs - base; }

    //! check the number of arguments after the command (and object)
    void need( int lo, int hi ) const
    {
      check(
        nargs() >= lo && nargs() <= hi,
        wrapper + "('" + cmd + "'...): expected " + ( lo == hi ? std::to_string( lo ) : std::to_string( lo ) + " to " + std::to_string( hi ) ) +
          " argument(s), found " + std::to_string( nargs() ) );
    }
    mxArray const * arg( int k ) const
    {
      check( k < nargs(), wrapper + "('" + cmd + "'...): missing argument " + std::to_string( k + 1 ) );
      return prhs[base + k];
    }
    Arr arr( int k, size_t rows = 1, bool any_dims = false ) const
    { return Arr::read( arg( k ), rows, ( "argument " + std::to_string( k + 1 ) ).c_str(), any_dims ); }
    double scalar( int k ) const { return arr( k ).scalar(); }
    integer integer_arg( int k ) const
    {
      double x = scalar( k );
      check( x == std::floor( x ), "argument " + std::to_string( k + 1 ) + " must be an integer" );
      return static_cast<integer>( x );
    }
    bool flag( int k ) const { return scalar( k ) != 0; }
    string str( int k ) const
    {
      mxArray const * m = arg( k );
      check( mxIsChar( m ), "argument " + std::to_string( k + 1 ) + " must be a string" );
      char * s = mxArrayToString( m );
      string r( s );
      mxFree( s );
      return r;
    }
    template <typename T> T & obj() const { return *Utils::mex_convert_mx_to_ptr<T>( prhs[1] ); }

    // --- outputs (an output beyond nlhs is silently dropped)
    void out( int k, mxArray * m ) const
    {
      if ( k < ( nlhs > 1 ? nlhs : 1 ) )
        plhs[k] = m;
      else
        mxDestroyArray( m );
    }
    void out( int k, Arr const & a ) const { out( k, a.to_mx() ); }
    void out_scalar( int k, double x ) const { out( k, mxCreateDoubleScalar( x ) ); }
    void out_bool( int k, bool x ) const { out( k, mxCreateLogicalScalar( x ) ); }
    void out_str( int k, string const & s ) const { out( k, mxCreateString( s.c_str() ) ); }
  };

  struct Command {
    std::function<void( Ctx & )> fn;
    int                          base;  // 1: no object; 2: the second argument is the object handle
  };
  using Table = std::unordered_map<string, Command>;

  //! command that does not use an object handle
  inline Command S( std::function<void( Ctx & )> f ) { return Command{ std::move( f ), 1 }; }
  //! command whose first argument (after the command string) is the object handle
  inline Command O( std::function<void( Ctx & )> f ) { return Command{ std::move( f ), 2 }; }

  inline void dispatch( char const * wrapper, Table const & table, int nlhs, mxArray * plhs[], int nrhs, mxArray const * prhs[] )
  {
    string msg;
    try
    {
      check( nrhs >= 1 && mxIsChar( prhs[0] ), string( wrapper ) + ": the first argument must be the command (a string)" );
      char * cmd_c = mxArrayToString( prhs[0] );
      string cmd( cmd_c );
      mxFree( cmd_c );
      auto it = table.find( cmd );
      check( it != table.end(), string( wrapper ) + ": unknown command '" + cmd + "'" );
      Ctx c{ nlhs, plhs, nrhs, prhs, it->second.base, cmd, wrapper };
      if ( c.base == 2 ) check( nrhs >= 2, string( wrapper ) + "('" + cmd + "',obj,...): missing object" );
      it->second.fn( c );
    }
    catch ( std::exception const & e )
    {
      msg = e.what();
    }
    catch ( ... )
    {
      msg = "unknown error";
    }
    if ( !msg.empty() ) mexErrMsgIdAndTxt( "Astro:error", "%s: %s", wrapper, msg.c_str() );
  }

  // ==========================================================================
  // helpers to write the tables
  // ==========================================================================

  //! `f(x)` applied element by element to the first argument
  template <typename F> inline void map1( Ctx const & c, F && f )
  {
    c.need( 1, 1 );
    Arr x = c.arr( 0 );
    Arr r = Arr::like( x );
    for ( size_t j = 0; j < x.N; ++j ) r.at( 0, j ) = f( x( 0, j ) );
    c.out( 0, r );
  }

  //! `f(x,y)` applied element by element (with broadcasting) to the first two arguments
  template <typename F> inline void map2( Ctx const & c, F && f )
  {
    c.need( 2, 2 );
    Arr x = c.arr( 0 );
    Arr y = c.arr( 1 );
    Arr r = make_out( 1, { &x, &y } );
    for ( size_t j = 0; j < r.N; ++j ) r.at( 0, j ) = f( x( 0, j ), y( 0, j ) );
    c.out( 0, r );
  }

}  // namespace AstroMex

#endif

//
// eof: AstroMex.hh
//

/*--------------------------------------------------------------------------*\
 |  Test of the Maple-generated partial derivatives of Astro.hh             |
 |                                                                          |
 |  Every function  astro_{x,y,z}_position__xo_D_i[_j],                     |
 |                  astro_{x,y,z}_velocity__xo_D_i[_j],                     |
 |                  astro_ray__xo_D_i[_j],  astro_vel__xo_D_i[_j]           |
 |  is compared against the header templates  astro_*__xo_def<T>:          |
 |                                                                          |
 |   - derivatives w.r.t. p,f,g,h,k,L : forward autodiff (dual2nd),         |
 |     tolerance 1e-10;                                                     |
 |   - derivatives involving muS or retrograde (plain real_type in the      |
 |     reference): 5-point finite differences (nested for 2nd order) on     |
 |     the reference, tolerance 1e-7.                                       |
 |                                                                          |
 |  The 271 functions are listed in a table (generated from the            |
 |  declarations); completeness of the table is verified by test.          |
\*--------------------------------------------------------------------------*/

#include "astro_test_utils.hh"

#include <array>
#include <cstddef>
#include <functional>
#include <map>
#include <set>
#include <tuple>

using namespace astro_test;
using namespace AstroLib;

namespace {

  using dual = autodiff::dual2nd;

  // slots of the full argument vector
  //   0:p 1:f 2:g 3:h 4:k 5:L   (templated in the reference)
  //   6:muS 7:retrograde        (plain real_type in the reference)
  using Args = std::array<real_type,8>;
  constexpr int n_templ = 6;

  enum class Fam { XP, YP, ZP, XV, YV, ZV, RAY, VEL };

  constexpr std::string_view
  fam_name( Fam f ) {
    switch ( f ) {
    case Fam::XP:  return "x_position";
    case Fam::YP:  return "y_position";
    case Fam::ZP:  return "z_position";
    case Fam::XV:  return "x_velocity";
    case Fam::YV:  return "y_velocity";
    case Fam::ZV:  return "z_velocity";
    case Fam::RAY: return "ray";
    case Fam::VEL: return "vel";
    }
    return "?";
  }

  //! number of arguments of the generated functions
  constexpr int
  fam_nargs( Fam f ) {
    switch ( f ) {
    case Fam::XP: case Fam::YP: case Fam::ZP: return 7;
    case Fam::XV: case Fam::YV: case Fam::ZV: return 8;
    case Fam::RAY:                            return 4;
    case Fam::VEL:                            return 5;
    }
    return 0;
  }

  //! argument index (1-based, as in the name _D_i_j) -> slot of Args
  constexpr int
  fam_slot( Fam f, int idx ) {
    constexpr int pos[7] = { 0, 1, 2, 3, 4, 5, 7 };
    constexpr int ray[4] = { 0, 1, 2, 5 };
    constexpr int vel[5] = { 0, 1, 2, 5, 6 };
    switch ( f ) {
    case Fam::XP: case Fam::YP: case Fam::ZP: return pos[idx-1];
    case Fam::XV: case Fam::YV: case Fam::ZV: return idx-1;
    case Fam::RAY:                            return ray[idx-1];
    case Fam::VEL:                            return vel[idx-1];
    }
    return -1;
  }

  constexpr std::array<std::string_view,8> slot_name { "p","f","g","h","k","L","muS","retrograde" };

  // ---------------------------------------------------------------------------
  // reference function (header templates)
  // ---------------------------------------------------------------------------
  template <typename T>
  T
  reference( Fam f, std::array<T,n_templ> const & v, real_type muS, real_type ro ) {
    auto const & [p,F,g,h,k,L] = v;
    switch ( f ) {
    case Fam::XP:  return astro_x_position__xo_def<T>( p, F, g, h, k, L, ro );
    case Fam::YP:  return astro_y_position__xo_def<T>( p, F, g, h, k, L, ro );
    case Fam::ZP:  return astro_z_position__xo_def<T>( p, F, g, h, k, L, ro );
    case Fam::XV:  return astro_x_velocity__xo_def<T>( p, F, g, h, k, L, muS, ro );
    case Fam::YV:  return astro_y_velocity__xo_def<T>( p, F, g, h, k, L, muS, ro );
    case Fam::ZV:  return astro_z_velocity__xo_def<T>( p, F, g, h, k, L, muS, ro );
    case Fam::RAY: return astro_ray__xo_def<T>( p, F, g, L );
    case Fam::VEL: return astro_vel__xo_def<T>( p, F, g, L, muS );
    }
    return T(0);
  }

  real_type
  value( Fam f, Args const & X ) {
    std::array<real_type,n_templ> v;
    for ( int i = 0; i < n_templ; ++i ) v[i] = X[i];
    return reference<real_type>( f, v, X[6], X[7] );
  }

  //! step of the finite differences for the non templated slots
  real_type
  fd_step( Args const & X, int slot ) {
    return slot == 6 ? 0.01*std::abs(X[6]) : 0.25; // muS: relative, retrograde: absolute
  }

  //! first derivative of the reference w.r.t. slot s
  real_type
  D1( Fam f, int s, Args const & X ) {
    if ( s < n_templ ) {
      std::array<dual,n_templ> v;
      for ( int i = 0; i < n_templ; ++i ) v[i] = X[i];
      v[s].val.grad = 1;                         // seed direction e1
      dual r = reference<dual>( f, v, X[6], X[7] );
      return r.val.grad;
    }
    return diff5(
      [&]( real_type x ) { Args Y = X; Y[s] = x; return value( f, Y ); },
      X[s], fd_step( X, s )
    );
  }

  //! second derivative of the reference w.r.t. slots s,t
  real_type
  D2( Fam f, int s, int t, Args const & X ) {
    if ( s < n_templ && t < n_templ ) {
      std::array<dual,n_templ> v;
      for ( int i = 0; i < n_templ; ++i ) v[i] = X[i];
      v[s].val.grad = 1;                         // e1
      v[t].grad.val = 1;                         // e2 (same variable if s==t)
      dual r = reference<dual>( f, v, X[6], X[7] );
      return r.grad.grad;
    }
    if ( t < n_templ ) std::swap( s, t );        // ensure t is a non-templated slot
    return diff5(
      [&]( real_type x ) { Args Y = X; Y[t] = x; return D1( f, s, Y ); },
      X[t], fd_step( X, t )
    );
  }

  // ---------------------------------------------------------------------------
  // the table of generated functions
  // ---------------------------------------------------------------------------
  struct E {
    std::string_view                          name;
    std::function<real_type(Args const &)>    call;
    Fam                                       fam;
    int                                       i;
    int                                       j;  // 0 for first order
    int                                       nargs;

    template <typename... A>
    E( std::string_view n, real_type (*fp)( A... ), Fam fm, int ii, int jj )
    : name(n), fam(fm), i(ii), j(jj), nargs( int(sizeof...(A)) )
    {
      static_assert( (std::same_as<A,real_type> && ...), "all arguments must be real_type" );
      if constexpr ( sizeof...(A) == 7 ) {
        call = [fp]( Args const & x ) { return fp( x[0],x[1],x[2],x[3],x[4],x[5],x[7] ); };
      } else if constexpr ( sizeof...(A) == 8 ) {
        call = [fp]( Args const & x ) { return fp( x[0],x[1],x[2],x[3],x[4],x[5],x[6],x[7] ); };
      } else if constexpr ( sizeof...(A) == 4 ) {
        call = [fp]( Args const & x ) { return fp( x[0],x[1],x[2],x[5] ); };
      } else {
        static_assert( sizeof...(A) == 5 );
        call = [fp]( Args const & x ) { return fp( x[0],x[1],x[2],x[5],x[6] ); };
      }
    }
  };

  // generated from the declarations in Astro.hh
  std::vector<E> const table {
    E{ "astro_x_position__xo_D_1", &AstroLib::astro_x_position__xo_D_1, Fam::XP, 1, 0 },
    E{ "astro_x_position__xo_D_1_1", &AstroLib::astro_x_position__xo_D_1_1, Fam::XP, 1, 1 },
    E{ "astro_x_position__xo_D_1_2", &AstroLib::astro_x_position__xo_D_1_2, Fam::XP, 1, 2 },
    E{ "astro_x_position__xo_D_1_3", &AstroLib::astro_x_position__xo_D_1_3, Fam::XP, 1, 3 },
    E{ "astro_x_position__xo_D_1_4", &AstroLib::astro_x_position__xo_D_1_4, Fam::XP, 1, 4 },
    E{ "astro_x_position__xo_D_1_5", &AstroLib::astro_x_position__xo_D_1_5, Fam::XP, 1, 5 },
    E{ "astro_x_position__xo_D_1_6", &AstroLib::astro_x_position__xo_D_1_6, Fam::XP, 1, 6 },
    E{ "astro_x_position__xo_D_1_7", &AstroLib::astro_x_position__xo_D_1_7, Fam::XP, 1, 7 },
    E{ "astro_x_position__xo_D_2", &AstroLib::astro_x_position__xo_D_2, Fam::XP, 2, 0 },
    E{ "astro_x_position__xo_D_2_2", &AstroLib::astro_x_position__xo_D_2_2, Fam::XP, 2, 2 },
    E{ "astro_x_position__xo_D_2_3", &AstroLib::astro_x_position__xo_D_2_3, Fam::XP, 2, 3 },
    E{ "astro_x_position__xo_D_2_4", &AstroLib::astro_x_position__xo_D_2_4, Fam::XP, 2, 4 },
    E{ "astro_x_position__xo_D_2_5", &AstroLib::astro_x_position__xo_D_2_5, Fam::XP, 2, 5 },
    E{ "astro_x_position__xo_D_2_6", &AstroLib::astro_x_position__xo_D_2_6, Fam::XP, 2, 6 },
    E{ "astro_x_position__xo_D_2_7", &AstroLib::astro_x_position__xo_D_2_7, Fam::XP, 2, 7 },
    E{ "astro_x_position__xo_D_3", &AstroLib::astro_x_position__xo_D_3, Fam::XP, 3, 0 },
    E{ "astro_x_position__xo_D_3_3", &AstroLib::astro_x_position__xo_D_3_3, Fam::XP, 3, 3 },
    E{ "astro_x_position__xo_D_3_4", &AstroLib::astro_x_position__xo_D_3_4, Fam::XP, 3, 4 },
    E{ "astro_x_position__xo_D_3_5", &AstroLib::astro_x_position__xo_D_3_5, Fam::XP, 3, 5 },
    E{ "astro_x_position__xo_D_3_6", &AstroLib::astro_x_position__xo_D_3_6, Fam::XP, 3, 6 },
    E{ "astro_x_position__xo_D_3_7", &AstroLib::astro_x_position__xo_D_3_7, Fam::XP, 3, 7 },
    E{ "astro_x_position__xo_D_4", &AstroLib::astro_x_position__xo_D_4, Fam::XP, 4, 0 },
    E{ "astro_x_position__xo_D_4_4", &AstroLib::astro_x_position__xo_D_4_4, Fam::XP, 4, 4 },
    E{ "astro_x_position__xo_D_4_5", &AstroLib::astro_x_position__xo_D_4_5, Fam::XP, 4, 5 },
    E{ "astro_x_position__xo_D_4_6", &AstroLib::astro_x_position__xo_D_4_6, Fam::XP, 4, 6 },
    E{ "astro_x_position__xo_D_4_7", &AstroLib::astro_x_position__xo_D_4_7, Fam::XP, 4, 7 },
    E{ "astro_x_position__xo_D_5", &AstroLib::astro_x_position__xo_D_5, Fam::XP, 5, 0 },
    E{ "astro_x_position__xo_D_5_5", &AstroLib::astro_x_position__xo_D_5_5, Fam::XP, 5, 5 },
    E{ "astro_x_position__xo_D_5_6", &AstroLib::astro_x_position__xo_D_5_6, Fam::XP, 5, 6 },
    E{ "astro_x_position__xo_D_5_7", &AstroLib::astro_x_position__xo_D_5_7, Fam::XP, 5, 7 },
    E{ "astro_x_position__xo_D_6", &AstroLib::astro_x_position__xo_D_6, Fam::XP, 6, 0 },
    E{ "astro_x_position__xo_D_6_6", &AstroLib::astro_x_position__xo_D_6_6, Fam::XP, 6, 6 },
    E{ "astro_x_position__xo_D_6_7", &AstroLib::astro_x_position__xo_D_6_7, Fam::XP, 6, 7 },
    E{ "astro_x_position__xo_D_7", &AstroLib::astro_x_position__xo_D_7, Fam::XP, 7, 0 },
    E{ "astro_x_position__xo_D_7_7", &AstroLib::astro_x_position__xo_D_7_7, Fam::XP, 7, 7 },
    E{ "astro_y_position__xo_D_1", &AstroLib::astro_y_position__xo_D_1, Fam::YP, 1, 0 },
    E{ "astro_y_position__xo_D_1_1", &AstroLib::astro_y_position__xo_D_1_1, Fam::YP, 1, 1 },
    E{ "astro_y_position__xo_D_1_2", &AstroLib::astro_y_position__xo_D_1_2, Fam::YP, 1, 2 },
    E{ "astro_y_position__xo_D_1_3", &AstroLib::astro_y_position__xo_D_1_3, Fam::YP, 1, 3 },
    E{ "astro_y_position__xo_D_1_4", &AstroLib::astro_y_position__xo_D_1_4, Fam::YP, 1, 4 },
    E{ "astro_y_position__xo_D_1_5", &AstroLib::astro_y_position__xo_D_1_5, Fam::YP, 1, 5 },
    E{ "astro_y_position__xo_D_1_6", &AstroLib::astro_y_position__xo_D_1_6, Fam::YP, 1, 6 },
    E{ "astro_y_position__xo_D_1_7", &AstroLib::astro_y_position__xo_D_1_7, Fam::YP, 1, 7 },
    E{ "astro_y_position__xo_D_2", &AstroLib::astro_y_position__xo_D_2, Fam::YP, 2, 0 },
    E{ "astro_y_position__xo_D_2_2", &AstroLib::astro_y_position__xo_D_2_2, Fam::YP, 2, 2 },
    E{ "astro_y_position__xo_D_2_3", &AstroLib::astro_y_position__xo_D_2_3, Fam::YP, 2, 3 },
    E{ "astro_y_position__xo_D_2_4", &AstroLib::astro_y_position__xo_D_2_4, Fam::YP, 2, 4 },
    E{ "astro_y_position__xo_D_2_5", &AstroLib::astro_y_position__xo_D_2_5, Fam::YP, 2, 5 },
    E{ "astro_y_position__xo_D_2_6", &AstroLib::astro_y_position__xo_D_2_6, Fam::YP, 2, 6 },
    E{ "astro_y_position__xo_D_2_7", &AstroLib::astro_y_position__xo_D_2_7, Fam::YP, 2, 7 },
    E{ "astro_y_position__xo_D_3", &AstroLib::astro_y_position__xo_D_3, Fam::YP, 3, 0 },
    E{ "astro_y_position__xo_D_3_3", &AstroLib::astro_y_position__xo_D_3_3, Fam::YP, 3, 3 },
    E{ "astro_y_position__xo_D_3_4", &AstroLib::astro_y_position__xo_D_3_4, Fam::YP, 3, 4 },
    E{ "astro_y_position__xo_D_3_5", &AstroLib::astro_y_position__xo_D_3_5, Fam::YP, 3, 5 },
    E{ "astro_y_position__xo_D_3_6", &AstroLib::astro_y_position__xo_D_3_6, Fam::YP, 3, 6 },
    E{ "astro_y_position__xo_D_3_7", &AstroLib::astro_y_position__xo_D_3_7, Fam::YP, 3, 7 },
    E{ "astro_y_position__xo_D_4", &AstroLib::astro_y_position__xo_D_4, Fam::YP, 4, 0 },
    E{ "astro_y_position__xo_D_4_4", &AstroLib::astro_y_position__xo_D_4_4, Fam::YP, 4, 4 },
    E{ "astro_y_position__xo_D_4_5", &AstroLib::astro_y_position__xo_D_4_5, Fam::YP, 4, 5 },
    E{ "astro_y_position__xo_D_4_6", &AstroLib::astro_y_position__xo_D_4_6, Fam::YP, 4, 6 },
    E{ "astro_y_position__xo_D_4_7", &AstroLib::astro_y_position__xo_D_4_7, Fam::YP, 4, 7 },
    E{ "astro_y_position__xo_D_5", &AstroLib::astro_y_position__xo_D_5, Fam::YP, 5, 0 },
    E{ "astro_y_position__xo_D_5_5", &AstroLib::astro_y_position__xo_D_5_5, Fam::YP, 5, 5 },
    E{ "astro_y_position__xo_D_5_6", &AstroLib::astro_y_position__xo_D_5_6, Fam::YP, 5, 6 },
    E{ "astro_y_position__xo_D_5_7", &AstroLib::astro_y_position__xo_D_5_7, Fam::YP, 5, 7 },
    E{ "astro_y_position__xo_D_6", &AstroLib::astro_y_position__xo_D_6, Fam::YP, 6, 0 },
    E{ "astro_y_position__xo_D_6_6", &AstroLib::astro_y_position__xo_D_6_6, Fam::YP, 6, 6 },
    E{ "astro_y_position__xo_D_6_7", &AstroLib::astro_y_position__xo_D_6_7, Fam::YP, 6, 7 },
    E{ "astro_y_position__xo_D_7", &AstroLib::astro_y_position__xo_D_7, Fam::YP, 7, 0 },
    E{ "astro_y_position__xo_D_7_7", &AstroLib::astro_y_position__xo_D_7_7, Fam::YP, 7, 7 },
    E{ "astro_z_position__xo_D_1", &AstroLib::astro_z_position__xo_D_1, Fam::ZP, 1, 0 },
    E{ "astro_z_position__xo_D_1_1", &AstroLib::astro_z_position__xo_D_1_1, Fam::ZP, 1, 1 },
    E{ "astro_z_position__xo_D_1_2", &AstroLib::astro_z_position__xo_D_1_2, Fam::ZP, 1, 2 },
    E{ "astro_z_position__xo_D_1_3", &AstroLib::astro_z_position__xo_D_1_3, Fam::ZP, 1, 3 },
    E{ "astro_z_position__xo_D_1_4", &AstroLib::astro_z_position__xo_D_1_4, Fam::ZP, 1, 4 },
    E{ "astro_z_position__xo_D_1_5", &AstroLib::astro_z_position__xo_D_1_5, Fam::ZP, 1, 5 },
    E{ "astro_z_position__xo_D_1_6", &AstroLib::astro_z_position__xo_D_1_6, Fam::ZP, 1, 6 },
    E{ "astro_z_position__xo_D_1_7", &AstroLib::astro_z_position__xo_D_1_7, Fam::ZP, 1, 7 },
    E{ "astro_z_position__xo_D_2", &AstroLib::astro_z_position__xo_D_2, Fam::ZP, 2, 0 },
    E{ "astro_z_position__xo_D_2_2", &AstroLib::astro_z_position__xo_D_2_2, Fam::ZP, 2, 2 },
    E{ "astro_z_position__xo_D_2_3", &AstroLib::astro_z_position__xo_D_2_3, Fam::ZP, 2, 3 },
    E{ "astro_z_position__xo_D_2_4", &AstroLib::astro_z_position__xo_D_2_4, Fam::ZP, 2, 4 },
    E{ "astro_z_position__xo_D_2_5", &AstroLib::astro_z_position__xo_D_2_5, Fam::ZP, 2, 5 },
    E{ "astro_z_position__xo_D_2_6", &AstroLib::astro_z_position__xo_D_2_6, Fam::ZP, 2, 6 },
    E{ "astro_z_position__xo_D_2_7", &AstroLib::astro_z_position__xo_D_2_7, Fam::ZP, 2, 7 },
    E{ "astro_z_position__xo_D_3", &AstroLib::astro_z_position__xo_D_3, Fam::ZP, 3, 0 },
    E{ "astro_z_position__xo_D_3_3", &AstroLib::astro_z_position__xo_D_3_3, Fam::ZP, 3, 3 },
    E{ "astro_z_position__xo_D_3_4", &AstroLib::astro_z_position__xo_D_3_4, Fam::ZP, 3, 4 },
    E{ "astro_z_position__xo_D_3_5", &AstroLib::astro_z_position__xo_D_3_5, Fam::ZP, 3, 5 },
    E{ "astro_z_position__xo_D_3_6", &AstroLib::astro_z_position__xo_D_3_6, Fam::ZP, 3, 6 },
    E{ "astro_z_position__xo_D_3_7", &AstroLib::astro_z_position__xo_D_3_7, Fam::ZP, 3, 7 },
    E{ "astro_z_position__xo_D_4", &AstroLib::astro_z_position__xo_D_4, Fam::ZP, 4, 0 },
    E{ "astro_z_position__xo_D_4_4", &AstroLib::astro_z_position__xo_D_4_4, Fam::ZP, 4, 4 },
    E{ "astro_z_position__xo_D_4_5", &AstroLib::astro_z_position__xo_D_4_5, Fam::ZP, 4, 5 },
    E{ "astro_z_position__xo_D_4_6", &AstroLib::astro_z_position__xo_D_4_6, Fam::ZP, 4, 6 },
    E{ "astro_z_position__xo_D_4_7", &AstroLib::astro_z_position__xo_D_4_7, Fam::ZP, 4, 7 },
    E{ "astro_z_position__xo_D_5", &AstroLib::astro_z_position__xo_D_5, Fam::ZP, 5, 0 },
    E{ "astro_z_position__xo_D_5_5", &AstroLib::astro_z_position__xo_D_5_5, Fam::ZP, 5, 5 },
    E{ "astro_z_position__xo_D_5_6", &AstroLib::astro_z_position__xo_D_5_6, Fam::ZP, 5, 6 },
    E{ "astro_z_position__xo_D_5_7", &AstroLib::astro_z_position__xo_D_5_7, Fam::ZP, 5, 7 },
    E{ "astro_z_position__xo_D_6", &AstroLib::astro_z_position__xo_D_6, Fam::ZP, 6, 0 },
    E{ "astro_z_position__xo_D_6_6", &AstroLib::astro_z_position__xo_D_6_6, Fam::ZP, 6, 6 },
    E{ "astro_z_position__xo_D_6_7", &AstroLib::astro_z_position__xo_D_6_7, Fam::ZP, 6, 7 },
    E{ "astro_z_position__xo_D_7", &AstroLib::astro_z_position__xo_D_7, Fam::ZP, 7, 0 },
    E{ "astro_z_position__xo_D_7_7", &AstroLib::astro_z_position__xo_D_7_7, Fam::ZP, 7, 7 },
    E{ "astro_x_velocity__xo_D_1", &AstroLib::astro_x_velocity__xo_D_1, Fam::XV, 1, 0 },
    E{ "astro_x_velocity__xo_D_1_1", &AstroLib::astro_x_velocity__xo_D_1_1, Fam::XV, 1, 1 },
    E{ "astro_x_velocity__xo_D_1_2", &AstroLib::astro_x_velocity__xo_D_1_2, Fam::XV, 1, 2 },
    E{ "astro_x_velocity__xo_D_1_3", &AstroLib::astro_x_velocity__xo_D_1_3, Fam::XV, 1, 3 },
    E{ "astro_x_velocity__xo_D_1_4", &AstroLib::astro_x_velocity__xo_D_1_4, Fam::XV, 1, 4 },
    E{ "astro_x_velocity__xo_D_1_5", &AstroLib::astro_x_velocity__xo_D_1_5, Fam::XV, 1, 5 },
    E{ "astro_x_velocity__xo_D_1_6", &AstroLib::astro_x_velocity__xo_D_1_6, Fam::XV, 1, 6 },
    E{ "astro_x_velocity__xo_D_1_7", &AstroLib::astro_x_velocity__xo_D_1_7, Fam::XV, 1, 7 },
    E{ "astro_x_velocity__xo_D_1_8", &AstroLib::astro_x_velocity__xo_D_1_8, Fam::XV, 1, 8 },
    E{ "astro_x_velocity__xo_D_2", &AstroLib::astro_x_velocity__xo_D_2, Fam::XV, 2, 0 },
    E{ "astro_x_velocity__xo_D_2_2", &AstroLib::astro_x_velocity__xo_D_2_2, Fam::XV, 2, 2 },
    E{ "astro_x_velocity__xo_D_2_3", &AstroLib::astro_x_velocity__xo_D_2_3, Fam::XV, 2, 3 },
    E{ "astro_x_velocity__xo_D_2_4", &AstroLib::astro_x_velocity__xo_D_2_4, Fam::XV, 2, 4 },
    E{ "astro_x_velocity__xo_D_2_5", &AstroLib::astro_x_velocity__xo_D_2_5, Fam::XV, 2, 5 },
    E{ "astro_x_velocity__xo_D_2_6", &AstroLib::astro_x_velocity__xo_D_2_6, Fam::XV, 2, 6 },
    E{ "astro_x_velocity__xo_D_2_7", &AstroLib::astro_x_velocity__xo_D_2_7, Fam::XV, 2, 7 },
    E{ "astro_x_velocity__xo_D_2_8", &AstroLib::astro_x_velocity__xo_D_2_8, Fam::XV, 2, 8 },
    E{ "astro_x_velocity__xo_D_3", &AstroLib::astro_x_velocity__xo_D_3, Fam::XV, 3, 0 },
    E{ "astro_x_velocity__xo_D_3_3", &AstroLib::astro_x_velocity__xo_D_3_3, Fam::XV, 3, 3 },
    E{ "astro_x_velocity__xo_D_3_4", &AstroLib::astro_x_velocity__xo_D_3_4, Fam::XV, 3, 4 },
    E{ "astro_x_velocity__xo_D_3_5", &AstroLib::astro_x_velocity__xo_D_3_5, Fam::XV, 3, 5 },
    E{ "astro_x_velocity__xo_D_3_6", &AstroLib::astro_x_velocity__xo_D_3_6, Fam::XV, 3, 6 },
    E{ "astro_x_velocity__xo_D_3_7", &AstroLib::astro_x_velocity__xo_D_3_7, Fam::XV, 3, 7 },
    E{ "astro_x_velocity__xo_D_3_8", &AstroLib::astro_x_velocity__xo_D_3_8, Fam::XV, 3, 8 },
    E{ "astro_x_velocity__xo_D_4", &AstroLib::astro_x_velocity__xo_D_4, Fam::XV, 4, 0 },
    E{ "astro_x_velocity__xo_D_4_4", &AstroLib::astro_x_velocity__xo_D_4_4, Fam::XV, 4, 4 },
    E{ "astro_x_velocity__xo_D_4_5", &AstroLib::astro_x_velocity__xo_D_4_5, Fam::XV, 4, 5 },
    E{ "astro_x_velocity__xo_D_4_6", &AstroLib::astro_x_velocity__xo_D_4_6, Fam::XV, 4, 6 },
    E{ "astro_x_velocity__xo_D_4_7", &AstroLib::astro_x_velocity__xo_D_4_7, Fam::XV, 4, 7 },
    E{ "astro_x_velocity__xo_D_4_8", &AstroLib::astro_x_velocity__xo_D_4_8, Fam::XV, 4, 8 },
    E{ "astro_x_velocity__xo_D_5", &AstroLib::astro_x_velocity__xo_D_5, Fam::XV, 5, 0 },
    E{ "astro_x_velocity__xo_D_5_5", &AstroLib::astro_x_velocity__xo_D_5_5, Fam::XV, 5, 5 },
    E{ "astro_x_velocity__xo_D_5_6", &AstroLib::astro_x_velocity__xo_D_5_6, Fam::XV, 5, 6 },
    E{ "astro_x_velocity__xo_D_5_7", &AstroLib::astro_x_velocity__xo_D_5_7, Fam::XV, 5, 7 },
    E{ "astro_x_velocity__xo_D_5_8", &AstroLib::astro_x_velocity__xo_D_5_8, Fam::XV, 5, 8 },
    E{ "astro_x_velocity__xo_D_6", &AstroLib::astro_x_velocity__xo_D_6, Fam::XV, 6, 0 },
    E{ "astro_x_velocity__xo_D_6_6", &AstroLib::astro_x_velocity__xo_D_6_6, Fam::XV, 6, 6 },
    E{ "astro_x_velocity__xo_D_6_7", &AstroLib::astro_x_velocity__xo_D_6_7, Fam::XV, 6, 7 },
    E{ "astro_x_velocity__xo_D_6_8", &AstroLib::astro_x_velocity__xo_D_6_8, Fam::XV, 6, 8 },
    E{ "astro_x_velocity__xo_D_7", &AstroLib::astro_x_velocity__xo_D_7, Fam::XV, 7, 0 },
    E{ "astro_x_velocity__xo_D_7_7", &AstroLib::astro_x_velocity__xo_D_7_7, Fam::XV, 7, 7 },
    E{ "astro_x_velocity__xo_D_7_8", &AstroLib::astro_x_velocity__xo_D_7_8, Fam::XV, 7, 8 },
    E{ "astro_x_velocity__xo_D_8", &AstroLib::astro_x_velocity__xo_D_8, Fam::XV, 8, 0 },
    E{ "astro_x_velocity__xo_D_8_8", &AstroLib::astro_x_velocity__xo_D_8_8, Fam::XV, 8, 8 },
    E{ "astro_y_velocity__xo_D_1", &AstroLib::astro_y_velocity__xo_D_1, Fam::YV, 1, 0 },
    E{ "astro_y_velocity__xo_D_1_1", &AstroLib::astro_y_velocity__xo_D_1_1, Fam::YV, 1, 1 },
    E{ "astro_y_velocity__xo_D_1_2", &AstroLib::astro_y_velocity__xo_D_1_2, Fam::YV, 1, 2 },
    E{ "astro_y_velocity__xo_D_1_3", &AstroLib::astro_y_velocity__xo_D_1_3, Fam::YV, 1, 3 },
    E{ "astro_y_velocity__xo_D_1_4", &AstroLib::astro_y_velocity__xo_D_1_4, Fam::YV, 1, 4 },
    E{ "astro_y_velocity__xo_D_1_5", &AstroLib::astro_y_velocity__xo_D_1_5, Fam::YV, 1, 5 },
    E{ "astro_y_velocity__xo_D_1_6", &AstroLib::astro_y_velocity__xo_D_1_6, Fam::YV, 1, 6 },
    E{ "astro_y_velocity__xo_D_1_7", &AstroLib::astro_y_velocity__xo_D_1_7, Fam::YV, 1, 7 },
    E{ "astro_y_velocity__xo_D_1_8", &AstroLib::astro_y_velocity__xo_D_1_8, Fam::YV, 1, 8 },
    E{ "astro_y_velocity__xo_D_2", &AstroLib::astro_y_velocity__xo_D_2, Fam::YV, 2, 0 },
    E{ "astro_y_velocity__xo_D_2_2", &AstroLib::astro_y_velocity__xo_D_2_2, Fam::YV, 2, 2 },
    E{ "astro_y_velocity__xo_D_2_3", &AstroLib::astro_y_velocity__xo_D_2_3, Fam::YV, 2, 3 },
    E{ "astro_y_velocity__xo_D_2_4", &AstroLib::astro_y_velocity__xo_D_2_4, Fam::YV, 2, 4 },
    E{ "astro_y_velocity__xo_D_2_5", &AstroLib::astro_y_velocity__xo_D_2_5, Fam::YV, 2, 5 },
    E{ "astro_y_velocity__xo_D_2_6", &AstroLib::astro_y_velocity__xo_D_2_6, Fam::YV, 2, 6 },
    E{ "astro_y_velocity__xo_D_2_7", &AstroLib::astro_y_velocity__xo_D_2_7, Fam::YV, 2, 7 },
    E{ "astro_y_velocity__xo_D_2_8", &AstroLib::astro_y_velocity__xo_D_2_8, Fam::YV, 2, 8 },
    E{ "astro_y_velocity__xo_D_3", &AstroLib::astro_y_velocity__xo_D_3, Fam::YV, 3, 0 },
    E{ "astro_y_velocity__xo_D_3_3", &AstroLib::astro_y_velocity__xo_D_3_3, Fam::YV, 3, 3 },
    E{ "astro_y_velocity__xo_D_3_4", &AstroLib::astro_y_velocity__xo_D_3_4, Fam::YV, 3, 4 },
    E{ "astro_y_velocity__xo_D_3_5", &AstroLib::astro_y_velocity__xo_D_3_5, Fam::YV, 3, 5 },
    E{ "astro_y_velocity__xo_D_3_6", &AstroLib::astro_y_velocity__xo_D_3_6, Fam::YV, 3, 6 },
    E{ "astro_y_velocity__xo_D_3_7", &AstroLib::astro_y_velocity__xo_D_3_7, Fam::YV, 3, 7 },
    E{ "astro_y_velocity__xo_D_3_8", &AstroLib::astro_y_velocity__xo_D_3_8, Fam::YV, 3, 8 },
    E{ "astro_y_velocity__xo_D_4", &AstroLib::astro_y_velocity__xo_D_4, Fam::YV, 4, 0 },
    E{ "astro_y_velocity__xo_D_4_4", &AstroLib::astro_y_velocity__xo_D_4_4, Fam::YV, 4, 4 },
    E{ "astro_y_velocity__xo_D_4_5", &AstroLib::astro_y_velocity__xo_D_4_5, Fam::YV, 4, 5 },
    E{ "astro_y_velocity__xo_D_4_6", &AstroLib::astro_y_velocity__xo_D_4_6, Fam::YV, 4, 6 },
    E{ "astro_y_velocity__xo_D_4_7", &AstroLib::astro_y_velocity__xo_D_4_7, Fam::YV, 4, 7 },
    E{ "astro_y_velocity__xo_D_4_8", &AstroLib::astro_y_velocity__xo_D_4_8, Fam::YV, 4, 8 },
    E{ "astro_y_velocity__xo_D_5", &AstroLib::astro_y_velocity__xo_D_5, Fam::YV, 5, 0 },
    E{ "astro_y_velocity__xo_D_5_5", &AstroLib::astro_y_velocity__xo_D_5_5, Fam::YV, 5, 5 },
    E{ "astro_y_velocity__xo_D_5_6", &AstroLib::astro_y_velocity__xo_D_5_6, Fam::YV, 5, 6 },
    E{ "astro_y_velocity__xo_D_5_7", &AstroLib::astro_y_velocity__xo_D_5_7, Fam::YV, 5, 7 },
    E{ "astro_y_velocity__xo_D_5_8", &AstroLib::astro_y_velocity__xo_D_5_8, Fam::YV, 5, 8 },
    E{ "astro_y_velocity__xo_D_6", &AstroLib::astro_y_velocity__xo_D_6, Fam::YV, 6, 0 },
    E{ "astro_y_velocity__xo_D_6_6", &AstroLib::astro_y_velocity__xo_D_6_6, Fam::YV, 6, 6 },
    E{ "astro_y_velocity__xo_D_6_7", &AstroLib::astro_y_velocity__xo_D_6_7, Fam::YV, 6, 7 },
    E{ "astro_y_velocity__xo_D_6_8", &AstroLib::astro_y_velocity__xo_D_6_8, Fam::YV, 6, 8 },
    E{ "astro_y_velocity__xo_D_7", &AstroLib::astro_y_velocity__xo_D_7, Fam::YV, 7, 0 },
    E{ "astro_y_velocity__xo_D_7_7", &AstroLib::astro_y_velocity__xo_D_7_7, Fam::YV, 7, 7 },
    E{ "astro_y_velocity__xo_D_7_8", &AstroLib::astro_y_velocity__xo_D_7_8, Fam::YV, 7, 8 },
    E{ "astro_y_velocity__xo_D_8", &AstroLib::astro_y_velocity__xo_D_8, Fam::YV, 8, 0 },
    E{ "astro_y_velocity__xo_D_8_8", &AstroLib::astro_y_velocity__xo_D_8_8, Fam::YV, 8, 8 },
    E{ "astro_z_velocity__xo_D_1", &AstroLib::astro_z_velocity__xo_D_1, Fam::ZV, 1, 0 },
    E{ "astro_z_velocity__xo_D_1_1", &AstroLib::astro_z_velocity__xo_D_1_1, Fam::ZV, 1, 1 },
    E{ "astro_z_velocity__xo_D_1_2", &AstroLib::astro_z_velocity__xo_D_1_2, Fam::ZV, 1, 2 },
    E{ "astro_z_velocity__xo_D_1_3", &AstroLib::astro_z_velocity__xo_D_1_3, Fam::ZV, 1, 3 },
    E{ "astro_z_velocity__xo_D_1_4", &AstroLib::astro_z_velocity__xo_D_1_4, Fam::ZV, 1, 4 },
    E{ "astro_z_velocity__xo_D_1_5", &AstroLib::astro_z_velocity__xo_D_1_5, Fam::ZV, 1, 5 },
    E{ "astro_z_velocity__xo_D_1_6", &AstroLib::astro_z_velocity__xo_D_1_6, Fam::ZV, 1, 6 },
    E{ "astro_z_velocity__xo_D_1_7", &AstroLib::astro_z_velocity__xo_D_1_7, Fam::ZV, 1, 7 },
    E{ "astro_z_velocity__xo_D_1_8", &AstroLib::astro_z_velocity__xo_D_1_8, Fam::ZV, 1, 8 },
    E{ "astro_z_velocity__xo_D_2", &AstroLib::astro_z_velocity__xo_D_2, Fam::ZV, 2, 0 },
    E{ "astro_z_velocity__xo_D_2_2", &AstroLib::astro_z_velocity__xo_D_2_2, Fam::ZV, 2, 2 },
    E{ "astro_z_velocity__xo_D_2_3", &AstroLib::astro_z_velocity__xo_D_2_3, Fam::ZV, 2, 3 },
    E{ "astro_z_velocity__xo_D_2_4", &AstroLib::astro_z_velocity__xo_D_2_4, Fam::ZV, 2, 4 },
    E{ "astro_z_velocity__xo_D_2_5", &AstroLib::astro_z_velocity__xo_D_2_5, Fam::ZV, 2, 5 },
    E{ "astro_z_velocity__xo_D_2_6", &AstroLib::astro_z_velocity__xo_D_2_6, Fam::ZV, 2, 6 },
    E{ "astro_z_velocity__xo_D_2_7", &AstroLib::astro_z_velocity__xo_D_2_7, Fam::ZV, 2, 7 },
    E{ "astro_z_velocity__xo_D_2_8", &AstroLib::astro_z_velocity__xo_D_2_8, Fam::ZV, 2, 8 },
    E{ "astro_z_velocity__xo_D_3", &AstroLib::astro_z_velocity__xo_D_3, Fam::ZV, 3, 0 },
    E{ "astro_z_velocity__xo_D_3_3", &AstroLib::astro_z_velocity__xo_D_3_3, Fam::ZV, 3, 3 },
    E{ "astro_z_velocity__xo_D_3_4", &AstroLib::astro_z_velocity__xo_D_3_4, Fam::ZV, 3, 4 },
    E{ "astro_z_velocity__xo_D_3_5", &AstroLib::astro_z_velocity__xo_D_3_5, Fam::ZV, 3, 5 },
    E{ "astro_z_velocity__xo_D_3_6", &AstroLib::astro_z_velocity__xo_D_3_6, Fam::ZV, 3, 6 },
    E{ "astro_z_velocity__xo_D_3_7", &AstroLib::astro_z_velocity__xo_D_3_7, Fam::ZV, 3, 7 },
    E{ "astro_z_velocity__xo_D_3_8", &AstroLib::astro_z_velocity__xo_D_3_8, Fam::ZV, 3, 8 },
    E{ "astro_z_velocity__xo_D_4", &AstroLib::astro_z_velocity__xo_D_4, Fam::ZV, 4, 0 },
    E{ "astro_z_velocity__xo_D_4_4", &AstroLib::astro_z_velocity__xo_D_4_4, Fam::ZV, 4, 4 },
    E{ "astro_z_velocity__xo_D_4_5", &AstroLib::astro_z_velocity__xo_D_4_5, Fam::ZV, 4, 5 },
    E{ "astro_z_velocity__xo_D_4_6", &AstroLib::astro_z_velocity__xo_D_4_6, Fam::ZV, 4, 6 },
    E{ "astro_z_velocity__xo_D_4_7", &AstroLib::astro_z_velocity__xo_D_4_7, Fam::ZV, 4, 7 },
    E{ "astro_z_velocity__xo_D_4_8", &AstroLib::astro_z_velocity__xo_D_4_8, Fam::ZV, 4, 8 },
    E{ "astro_z_velocity__xo_D_5", &AstroLib::astro_z_velocity__xo_D_5, Fam::ZV, 5, 0 },
    E{ "astro_z_velocity__xo_D_5_5", &AstroLib::astro_z_velocity__xo_D_5_5, Fam::ZV, 5, 5 },
    E{ "astro_z_velocity__xo_D_5_6", &AstroLib::astro_z_velocity__xo_D_5_6, Fam::ZV, 5, 6 },
    E{ "astro_z_velocity__xo_D_5_7", &AstroLib::astro_z_velocity__xo_D_5_7, Fam::ZV, 5, 7 },
    E{ "astro_z_velocity__xo_D_5_8", &AstroLib::astro_z_velocity__xo_D_5_8, Fam::ZV, 5, 8 },
    E{ "astro_z_velocity__xo_D_6", &AstroLib::astro_z_velocity__xo_D_6, Fam::ZV, 6, 0 },
    E{ "astro_z_velocity__xo_D_6_6", &AstroLib::astro_z_velocity__xo_D_6_6, Fam::ZV, 6, 6 },
    E{ "astro_z_velocity__xo_D_6_7", &AstroLib::astro_z_velocity__xo_D_6_7, Fam::ZV, 6, 7 },
    E{ "astro_z_velocity__xo_D_6_8", &AstroLib::astro_z_velocity__xo_D_6_8, Fam::ZV, 6, 8 },
    E{ "astro_z_velocity__xo_D_7", &AstroLib::astro_z_velocity__xo_D_7, Fam::ZV, 7, 0 },
    E{ "astro_z_velocity__xo_D_7_7", &AstroLib::astro_z_velocity__xo_D_7_7, Fam::ZV, 7, 7 },
    E{ "astro_z_velocity__xo_D_7_8", &AstroLib::astro_z_velocity__xo_D_7_8, Fam::ZV, 7, 8 },
    E{ "astro_z_velocity__xo_D_8", &AstroLib::astro_z_velocity__xo_D_8, Fam::ZV, 8, 0 },
    E{ "astro_z_velocity__xo_D_8_8", &AstroLib::astro_z_velocity__xo_D_8_8, Fam::ZV, 8, 8 },
    E{ "astro_ray__xo_D_1", &AstroLib::astro_ray__xo_D_1, Fam::RAY, 1, 0 },
    E{ "astro_ray__xo_D_2", &AstroLib::astro_ray__xo_D_2, Fam::RAY, 2, 0 },
    E{ "astro_ray__xo_D_3", &AstroLib::astro_ray__xo_D_3, Fam::RAY, 3, 0 },
    E{ "astro_ray__xo_D_4", &AstroLib::astro_ray__xo_D_4, Fam::RAY, 4, 0 },
    E{ "astro_ray__xo_D_1_1", &AstroLib::astro_ray__xo_D_1_1, Fam::RAY, 1, 1 },
    E{ "astro_ray__xo_D_1_2", &AstroLib::astro_ray__xo_D_1_2, Fam::RAY, 1, 2 },
    E{ "astro_ray__xo_D_1_3", &AstroLib::astro_ray__xo_D_1_3, Fam::RAY, 1, 3 },
    E{ "astro_ray__xo_D_1_4", &AstroLib::astro_ray__xo_D_1_4, Fam::RAY, 1, 4 },
    E{ "astro_ray__xo_D_2_2", &AstroLib::astro_ray__xo_D_2_2, Fam::RAY, 2, 2 },
    E{ "astro_ray__xo_D_2_3", &AstroLib::astro_ray__xo_D_2_3, Fam::RAY, 2, 3 },
    E{ "astro_ray__xo_D_2_4", &AstroLib::astro_ray__xo_D_2_4, Fam::RAY, 2, 4 },
    E{ "astro_ray__xo_D_3_3", &AstroLib::astro_ray__xo_D_3_3, Fam::RAY, 3, 3 },
    E{ "astro_ray__xo_D_3_4", &AstroLib::astro_ray__xo_D_3_4, Fam::RAY, 3, 4 },
    E{ "astro_ray__xo_D_4_4", &AstroLib::astro_ray__xo_D_4_4, Fam::RAY, 4, 4 },
    E{ "astro_vel__xo_D_1", &AstroLib::astro_vel__xo_D_1, Fam::VEL, 1, 0 },
    E{ "astro_vel__xo_D_2", &AstroLib::astro_vel__xo_D_2, Fam::VEL, 2, 0 },
    E{ "astro_vel__xo_D_3", &AstroLib::astro_vel__xo_D_3, Fam::VEL, 3, 0 },
    E{ "astro_vel__xo_D_4", &AstroLib::astro_vel__xo_D_4, Fam::VEL, 4, 0 },
    E{ "astro_vel__xo_D_5", &AstroLib::astro_vel__xo_D_5, Fam::VEL, 5, 0 },
    E{ "astro_vel__xo_D_1_1", &AstroLib::astro_vel__xo_D_1_1, Fam::VEL, 1, 1 },
    E{ "astro_vel__xo_D_1_2", &AstroLib::astro_vel__xo_D_1_2, Fam::VEL, 1, 2 },
    E{ "astro_vel__xo_D_1_3", &AstroLib::astro_vel__xo_D_1_3, Fam::VEL, 1, 3 },
    E{ "astro_vel__xo_D_1_4", &AstroLib::astro_vel__xo_D_1_4, Fam::VEL, 1, 4 },
    E{ "astro_vel__xo_D_1_5", &AstroLib::astro_vel__xo_D_1_5, Fam::VEL, 1, 5 },
    E{ "astro_vel__xo_D_2_2", &AstroLib::astro_vel__xo_D_2_2, Fam::VEL, 2, 2 },
    E{ "astro_vel__xo_D_2_3", &AstroLib::astro_vel__xo_D_2_3, Fam::VEL, 2, 3 },
    E{ "astro_vel__xo_D_2_4", &AstroLib::astro_vel__xo_D_2_4, Fam::VEL, 2, 4 },
    E{ "astro_vel__xo_D_2_5", &AstroLib::astro_vel__xo_D_2_5, Fam::VEL, 2, 5 },
    E{ "astro_vel__xo_D_3_3", &AstroLib::astro_vel__xo_D_3_3, Fam::VEL, 3, 3 },
    E{ "astro_vel__xo_D_3_4", &AstroLib::astro_vel__xo_D_3_4, Fam::VEL, 3, 4 },
    E{ "astro_vel__xo_D_3_5", &AstroLib::astro_vel__xo_D_3_5, Fam::VEL, 3, 5 },
    E{ "astro_vel__xo_D_4_4", &AstroLib::astro_vel__xo_D_4_4, Fam::VEL, 4, 4 },
    E{ "astro_vel__xo_D_4_5", &AstroLib::astro_vel__xo_D_4_5, Fam::VEL, 4, 5 },
    E{ "astro_vel__xo_D_5_5", &AstroLib::astro_vel__xo_D_5_5, Fam::VEL, 5, 5 },
  };

  // number of declared functions: 3*(7+28) + 3*(8+36) + (4+10) + (5+15)
  constexpr std::size_t expected_count = 3*(7+28) + 3*(8+36) + (4+10) + (5+15);
  static_assert( expected_count == 271 );

  // ---------------------------------------------------------------------------
  // random admissible points
  // ---------------------------------------------------------------------------
  Args
  random_point( Rand & R, int n ) {
    for (;;) {
      Args X;
      X[0] = R( 0.3, 5.0 );
      real_type e   = std::sqrt( 0.9 * R(0,1) ) * 0.999;
      real_type phi = R( -pi, pi );
      X[1] = e * std::cos(phi);
      X[2] = e * std::sin(phi);
      X[3] = R( -0.8, 0.8 );
      X[4] = R( -0.8, 0.8 );
      X[5] = R( -7.0, 7.0 );
      X[6] = (n%2==0) ? R( 1e-4, 2.0 ) : std::exp( R( std::log(1e-4), std::log(2.0) ) );
      X[7] = (n%2==0) ? +1.0 : -1.0;
      if ( 1 + X[1]*std::cos(X[5]) + X[2]*std::sin(X[5]) > 0.1 ) return X;
    }
  }

  struct FuncStat {
    long      n_fail   {0};
    real_type worst    {0};
    Args      where    {};
    real_type got      {0};
    real_type ref      {0};
  };

} // anonymous namespace

int
main() {

  // -------------------------------------------------------------------------
  guarded( "autodiff seeding convention (x*y, x^2*y)", [] {
    std::array<dual,2> v { dual(3.0), dual(5.0) };
    // d2/dxdy (x*y) = 1
    v[0].val.grad = 1; v[1].grad.val = 1;
    dual r = v[0]*v[1];
    check_close( r.val.val,   15.0, 1e-14, "x*y value" );
    check_close( r.val.grad,   5.0, 1e-14, "d/dx (x*y)" );
    check_close( r.grad.val,   3.0, 1e-14, "d/dy (x*y)" );
    check_close( r.grad.grad,  1.0, 1e-14, "d2/dxdy (x*y)" );
    // d2/dx2 (x^2 y) = 2y
    dual x = 3.0, y = 5.0;
    x.val.grad = 1; x.grad.val = 1;
    dual q = x*x*y;
    check_close( q.val.grad,  30.0, 1e-14, "d/dx (x^2 y)" );
    check_close( q.grad.grad, 10.0, 1e-14, "d2/dx2 (x^2 y)" );
    // reference D1/D2 on a real family against an analytic formula:
    // ray = p/(1+f cosL+g sinL)
    Args X { 2.0, 0.3, -0.2, 0.1, 0.2, 0.7, 1.0, 1.0 };
    real_type den = 1 + X[1]*std::cos(X[5]) + X[2]*std::sin(X[5]);
    check_close( D1( Fam::RAY, 0, X ), 1/den, 1e-13, "ray_p analytic" );
    check_close( D1( Fam::RAY, 1, X ), -X[0]*std::cos(X[5])/(den*den), 1e-13, "ray_f analytic" );
    check_close( D2( Fam::RAY, 1, 2, X ), 2*X[0]*std::cos(X[5])*std::sin(X[5])/(den*den*den), 1e-13, "ray_fg analytic" );
    check_close( D2( Fam::RAY, 0, 0, X ), 0.0, 1e-13, "ray_pp analytic" );
    // FD side: vel w.r.t. muS is sqrt-homogeneous: vel = sqrt(muS) * c
    //   d/dmuS = vel/(2 muS),  d2/dmuS2 = -vel/(4 muS^2)
    Args Y { 1.3, 0.1, 0.2, 0.0, 0.0, 1.1, 0.7, 1.0 };
    real_type vv = value( Fam::VEL, Y );
    check_close( D1( Fam::VEL, 6, Y ), vv/(2*Y[6]),        1e-7, "vel_muS analytic (FD)" );
    check_close( D2( Fam::VEL, 6, 6, Y ), -vv/(4*Y[6]*Y[6]), 1e-6, "vel_muS_muS analytic (FD nested)" );
  } );

  // -------------------------------------------------------------------------
  guarded( "table completeness", [] {
    check( table.size() == expected_count,
           fmt::format( "table has {} entries, declarations are {}", table.size(), expected_count ) );
    std::set<std::tuple<int,int,int>> seen;
    for ( E const & e : table ) {
      bool ok = seen.emplace( int(e.fam), e.i, e.j ).second;
      check( ok, fmt::format( "duplicate entry {}", e.name ) );
      check( e.nargs == fam_nargs(e.fam), fmt::format( "{}: wrong arity {}", e.name, e.nargs ) );
      int n = e.nargs;
      check( e.i >= 1 && e.i <= n && (e.j == 0 || (e.j >= e.i && e.j <= n)),
             fmt::format( "{}: index out of range", e.name ) );
      // the name must be consistent with the table fields
      std::string expect = fmt::format( "astro_{}__xo_D_{}", fam_name(e.fam), e.i );
      if ( e.j > 0 ) expect += fmt::format( "_{}", e.j );
      check( e.name == expect, fmt::format( "{}: name differs from {}", e.name, expect ) );
    }
    // every (i<=j) pair of every family is present
    for ( int fi = 0; fi < 8; ++fi ) {
      Fam f = static_cast<Fam>(fi);
      int n = fam_nargs(f);
      for ( int i = 1; i <= n; ++i ) {
        check( seen.contains( {fi,i,0} ), fmt::format( "missing first derivative {} {}", fam_name(f), i ) );
        for ( int j = i; j <= n; ++j )
          check( seen.contains( {fi,i,j} ), fmt::format( "missing second derivative {} {} {}", fam_name(f), i, j ) );
      }
    }
  } );

  // -------------------------------------------------------------------------
  // main sweep: every function at many random points
  // -------------------------------------------------------------------------
  std::map<std::string_view,FuncStat> fstat;
  constexpr int       n_points = 150;
  constexpr real_type tol_ad   = 1e-10;
  constexpr real_type tol_fd   = 1e-7;

  for ( int fi = 0; fi < 8; ++fi ) {
    Fam const f = static_cast<Fam>(fi);
    guarded( fmt::format( "{}: first and second derivatives, {} points", fam_name(f), n_points ), [&] {
      Rand R( 987654321ull + 17ull*fi );
      for ( int n = 0; n < n_points; ++n ) {
        Args const X = random_point( R, n );
        for ( E const & e : table ) {
          if ( e.fam != f ) continue;
          int  si  = fam_slot( f, e.i );
          int  sj  = e.j > 0 ? fam_slot( f, e.j ) : -1;
          bool fd  = si >= n_templ || sj >= n_templ;
          real_type tol = fd ? tol_fd : tol_ad;
          real_type got = 0, ref = 0;
          bool ok = false;
          try {
            got = e.call( X );
            ref = sj < 0 ? D1( f, si, X ) : D2( f, si, sj, X );
            ok  = is_close( got, ref, tol );
          } catch ( std::exception const & ex ) {
            check( false, fmt::format( "{}: exception {}", e.name, ex.what() ) );
            ++fstat[e.name].n_fail;
            continue;
          }
          FuncStat & st = fstat[e.name];
          real_type err = std::abs(got-ref) / ( 1 + std::max(std::abs(got),std::abs(ref)) );
          if ( !(err <= st.worst) ) { // also catches nan
            st.worst = err; st.where = X; st.got = got; st.ref = ref;
          }
          if ( !ok ) ++st.n_fail;
          check( ok, fmt::format(
            "{} [d/d{}{}{}] got {:.16g} ref {:.16g} err {:.2g} at p={:.6g} f={:.6g} g={:.6g} h={:.6g} k={:.6g} L={:.6g} muS={:.6g} ro={}",
            e.name, slot_name[si], sj < 0 ? "" : " d/d", sj < 0 ? "" : slot_name[sj],
            got, ref, err, X[0], X[1], X[2], X[3], X[4], X[5], X[6], X[7] ) );
        }
      }
    } );
  }

  // summary: per-function worst error, and the list of disagreeing functions
  {
    real_type worst_ad = 0, worst_fd = 0;
    int n_bad = 0;
    for ( E const & e : table ) {
      FuncStat const & st = fstat[e.name];
      bool fd = fam_slot(e.fam,e.i) >= n_templ || (e.j > 0 && fam_slot(e.fam,e.j) >= n_templ);
      (fd ? worst_fd : worst_ad) = std::max( fd ? worst_fd : worst_ad, st.worst );
      if ( st.n_fail > 0 ) {
        ++n_bad;
        fmt::print( "  DISAGREE {} : {} failing points of {}, worst rel err {:.3g}\n", e.name, st.n_fail, n_points, st.worst );
      }
    }
    fmt::print(
      "  functions tested {}, disagreeing {}; worst error: autodiff-checked {:.3g}, FD-checked {:.3g}\n",
      table.size(), n_bad, worst_ad, worst_fd
    );
    check( n_bad == 0, fmt::format( "{} generated functions disagree with the reference", n_bad ) );
  }

  return report( "test_generated_derivatives" );
}

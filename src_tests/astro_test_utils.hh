/*--------------------------------------------------------------------------*\
 |  Minimal self-contained test harness for the Astro library (C++20).     |
 |                                                                          |
 |  - no external dependency (no network, no framework);                    |
 |  - every check records file/line through std::source_location;           |
 |  - tolerances are mixed absolute/relative:                               |
 |        |a-b| <= tol * (1 + max(|a|,|b|))                                 |
 |  - angles are compared modulo 2*pi;                                      |
 |  - derivatives are checked against a 5-point (O(h^4)) central stencil.   |
\*--------------------------------------------------------------------------*/

#pragma once

#ifndef ASTRO_TEST_UTILS_HH
#define ASTRO_TEST_UTILS_HH

#include "Astro.hh"

#include <cmath>
#include <concepts>
#include <exception>
#include <functional>
#include <numbers>
#include <random>
#include <source_location>
#include <string>
#include <string_view>
#include <type_traits>
#include <vector>

namespace astro_test {

  using AstroLib::real_type;
  using AstroLib::integer;
  using AstroLib::dvec3_t;
  using AstroLib::Equinoctial;
  using AstroLib::Keplerian;

  inline constexpr real_type pi  { std::numbers::pi_v<real_type> };
  inline constexpr real_type pi2 { 2*std::numbers::pi_v<real_type> };

  // ---------------------------------------------------------------------------
  // bookkeeping
  // ---------------------------------------------------------------------------
  struct Stats {
    long        checks   {0};
    long        failures {0};
    std::string section  {"<none>"};
    int         printed  {0}; // limit the output for massive failures
  };

  inline Stats & stats() { static Stats s; return s; }

  inline void section( std::string_view name ) {
    stats().section = name;
    fmt::print( "  -- {}\n", name );
  }

  inline
  bool
  check(
    bool                 ok,
    std::string_view     what,
    std::source_location loc = std::source_location::current()
  ) {
    Stats & S = stats();
    ++S.checks;
    if ( !ok ) {
      ++S.failures;
      if ( S.printed++ < 60 )
        fmt::print( "  FAIL [{}] {}:{}  {}\n", S.section, loc.file_name(), loc.line(), what );
    }
    return ok;
  }

  template <std::floating_point T>
  [[nodiscard]] inline bool
  is_close( T a, T b, T tol ) {
    using std::abs;
    using std::max;
    if ( !std::isfinite(a) || !std::isfinite(b) ) return false;
    return abs(a-b) <= tol * ( 1 + max(abs(a),abs(b)) );
  }

  template <std::floating_point T>
  inline
  bool
  check_close(
    T                    a,
    T                    b,
    T                    tol,
    std::string_view     what,
    std::source_location loc = std::source_location::current()
  ) {
    bool ok = is_close(a,b,tol);
    if ( !ok ) {
      return check( false, fmt::format( "{}: {:.16g} vs {:.16g} (diff {:.3g}, tol {:.1g})", what, a, b, a-b, tol ), loc );
    }
    return check( true, what, loc );
  }

  //! wrap an angle difference in (-pi,pi]
  template <std::floating_point T>
  [[nodiscard]] inline T
  angle_diff( T a, T b ) {
    return std::remainder( a-b, T(2*std::numbers::pi_v<T>) );
  }

  template <std::floating_point T>
  inline
  bool
  check_angle(
    T                    a,
    T                    b,
    T                    tol,
    std::string_view     what,
    std::source_location loc = std::source_location::current()
  ) {
    T d = angle_diff(a,b);
    bool ok = std::isfinite(d) && std::abs(d) <= tol;
    if ( !ok ) {
      return check( false, fmt::format( "{}: angles {:.16g} vs {:.16g} (wrapped diff {:.3g}, tol {:.1g})", what, a, b, d, tol ), loc );
    }
    return check( true, what, loc );
  }

  inline
  bool
  check_vec(
    dvec3_t const &      a,
    dvec3_t const &      b,
    real_type            tol,
    std::string_view     what,
    std::source_location loc = std::source_location::current()
  ) {
    real_type na = a.norm(), nb = b.norm();
    real_type d  = (a-b).norm();
    bool ok = std::isfinite(d) && d <= tol * ( 1 + std::max(na,nb) );
    if ( !ok ) {
      return check(
        false,
        fmt::format(
          "{}: [{:.12g},{:.12g},{:.12g}] vs [{:.12g},{:.12g},{:.12g}] (|diff| {:.3g})",
          what, a(0), a(1), a(2), b(0), b(1), b(2), d
        ),
        loc
      );
    }
    return check( true, what, loc );
  }

  //!
  //! Run a test body; an exception thrown by the library counts as a failure
  //! (Utils::Check throws on violated preconditions / non convergence).
  //!
  template <std::invocable F>
  inline void
  guarded( std::string_view name, F && body ) {
    section( name );
    try {
      std::invoke( std::forward<F>(body) );
    } catch ( std::exception const & e ) {
      check( false, fmt::format( "unexpected exception: {}", e.what() ) );
    } catch ( ... ) {
      check( false, "unexpected unknown exception" );
    }
  }

  //!
  //! Expect that the body throws (used for documented preconditions).
  //!
  template <std::invocable F>
  inline void
  expect_throw(
    std::string_view     what,
    F &&                 body,
    std::source_location loc = std::source_location::current()
  ) {
    bool thrown = false;
    try { std::invoke( std::forward<F>(body) ); }
    catch ( ... ) { thrown = true; }
    check( thrown, fmt::format( "expected exception: {}", what ), loc );
  }

  inline
  int
  report( std::string_view name ) {
    Stats const & S = stats();
    fmt::print(
      "\n{}: {} checks, {} failures -> {}\n",
      name, S.checks, S.failures, S.failures == 0 ? "PASSED" : "FAILED"
    );
    return S.failures == 0 ? 0 : 1;
  }

  // ---------------------------------------------------------------------------
  // numerical differentiation (5-point stencil, error O(h^4))
  // ---------------------------------------------------------------------------
  //! the result is materialized (no Eigen expression template referring to
  //! destroyed locals)
  template <typename F>
  requires std::invocable<F,real_type>
  [[nodiscard]] inline std::decay_t<std::invoke_result_t<F,real_type>>
  diff5( F && fun, real_type x, real_type h ) {
    using R = std::decay_t<std::invoke_result_t<F,real_type>>;
    R fp1 = fun(x+h);
    R fm1 = fun(x-h);
    R fp2 = fun(x+2*h);
    R fm2 = fun(x-2*h);
    R res = ( (fm2-fp2) + 8*(fp1-fm1) ) / (12*h);
    return res;
  }

  // ---------------------------------------------------------------------------
  // deterministic random generator
  // ---------------------------------------------------------------------------
  class Rand {
    std::mt19937_64 m_gen;
  public:
    explicit Rand( std::uint64_t seed = 20261224 ) : m_gen(seed) {}
    real_type operator()( real_type a, real_type b ) {
      return std::uniform_real_distribution<real_type>(a,b)(m_gen);
    }
    bool coin() { return std::bernoulli_distribution(0.5)(m_gen); }
    dvec3_t vec( real_type a, real_type b ) {
      dvec3_t v; v << (*this)(a,b), (*this)(a,b), (*this)(a,b); return v;
    }
  };

  // ---------------------------------------------------------------------------
  // sample orbits
  // ---------------------------------------------------------------------------
  //! muS of the Sun in UA^3/DAY^2
  inline constexpr real_type muS { AstroLib::muSun_UA3DAY2 };

  //! A representative set of Keplerian elements (elliptic and hyperbolic,
  //! prograde and retrograde, low/high inclination, low/high eccentricity).
  inline
  std::vector<Keplerian>
  sample_keplerian( bool with_hyperbolic, int n_random = 40, std::uint64_t seed = 7 ) {
    std::vector<Keplerian> v;
    //                a     e     i      Omega omega
    v.push_back( { 1.0,  0.0167, 0.0003, 0.30, 1.80 } ); // Earth-like
    v.push_back( { 1.52, 0.093,  0.032,  0.86, 5.00 } ); // Mars-like
    v.push_back( { 2.70, 0.30,   0.60,   2.00, 4.00 } );
    v.push_back( { 3.10, 0.75,   1.20,  -1.00, 0.50 } );
    v.push_back( { 1.30, 0.97,   0.40,   5.50, 2.50 } ); // near parabolic
    v.push_back( { 0.80, 0.20,   2.40,   1.00, 1.00 } ); // retrograde
    v.push_back( { 1.10, 0.50,   3.00,   4.00, 3.00 } ); // almost polar-retro
    v.push_back( { 1.60, 0.10,   1.5707, 0.70, 0.20 } ); // ~polar
    if ( with_hyperbolic ) {
      v.push_back( { -2.0, 1.50,  0.50,  1.00, 2.00 } );
      v.push_back( { -0.5, 3.00,  2.50,  2.00, 4.00 } );
      v.push_back( { -5.0, 1.05,  0.10,  3.00, 0.30 } );
    }
    Rand R(seed);
    for ( int i = 0; i < n_random; ++i ) {
      Keplerian K;
      bool hyp = with_hyperbolic && (i%4 == 3);
      K.e     = hyp ? R(1.05,4.0) : R(0.0,0.95);
      K.a     = hyp ? -R(0.3,5.0) : R(0.3,30.0);
      K.i     = R(0.01,pi-0.01);
      K.Omega = R(-pi,pi);
      K.omega = R(-pi,pi);
      v.push_back(K);
    }
    return v;
  }

  //! maximum true anomaly reachable on a hyperbola (asymptote)
  [[nodiscard]] inline real_type
  theta_infinity( real_type e ) { return std::acos(-1/e); }

}

#endif

/*--------------------------------------------------------------------------*\
 |                                                                          |
 |  Copyright (C) 2017                                                      |
 |                                                                          |
 |         , __                 , __                                        |
 |        /|/  \               /|/  \                                       |
 |         | __/ _   ,_         | __/ _   ,_                                |
 |         |   \|/  /  |  |   | |   \|/  /  |  |   |                        |
 |         |(__/|__/   |_/ \_/|/|(__/|__/   |_/ \_/|/                       |
 |                           /|                   /|                        |
 |                           \|                   \|                        |
 |                                                                          |
 |      Enrico Bertolazzi                                                   |
 |      Dipartimento di Ingegneria Industriale                              |
 |      Università degli Studi di Trento                                    |
 |      email: enrico.bertolazzi@unitn.it                                   |
 |                                                                          |
\*--------------------------------------------------------------------------*/

///
/// @file Utils_search_intervals2.hh
/// @brief Interval search on a sorted array accelerated by a uniform lookup table.
///

#pragma once

#ifndef UTILS_SEARCH_INTERVALS2_HH
#define UTILS_SEARCH_INTERVALS2_HH

#include "Utils.hh"

#include <algorithm>
#include <atomic>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <format>
#include <iostream>
#include <limits>
#include <memory>
#include <mutex>
#include <thread>
#include <type_traits>
#include <utility>
#include <vector>

namespace Utils
{
  /*\
   |   ____                      _     ___       _                       _
   |  / ___|  ___  __ _ _ __ ___| |__ |_ _|_ __ | |_ ___ _ ____   ____ _| |
   |  \___ \ / _ \/ _` | '__/ __| '_ \ | || '_ \| __/ _ \ '__\ \ / / _` | |
   |   ___) |  __/ (_| | | | (__| | | || || | | | ||  __/ |   \ V / (_| | |
   |  |____/ \___|\__,_|_|  \___|_| |_|___|_| |_|\__\___|_|    \_/ \__,_|_|
  \*/

  ///
  /// @brief Locates the interval of a sorted array that contains a query point.
  ///
  /// Given nodes \f$ X_0 \le X_1 \le \dots \le X_{n-1} \f$, find() returns the index
  /// \f$ i \in [0, n-2] \f$ such that \f$ X_i \le x < X_{i+1} \f$. It is the search used
  /// by spline and curve evaluators to pick the segment to evaluate.
  ///
  /// ## Algorithm
  ///
  /// The range \f$ [X_0, X_{n-1}] \f$ is split into `table_size` cells of equal width.
  /// For every cell the table stores a pair `[LO, HI]` of node indices that brackets
  /// every \f$ x \f$ falling in the cell. find() then
  ///
  /// 1. maps \f$ x \f$ to its cell in \f$ O(1) \f$;
  /// 2. runs a binary search restricted to `[LO, HI]`.
  ///
  /// For roughly uniform nodes the cost is \f$ O(\log(n / \text{table\_size})) \f$. The
  /// table size is chosen by the rebuild as \f$ \sqrt{n}\,\log n \f$ clamped to
  /// \f$ [128, 2048] \f$.
  ///
  /// ## Memory
  ///
  /// The table read by find() holds two integers per cell, with the cell count rounded
  /// up to a power of two: 128 cells (1 KB for `int`) for \f$ n \lesssim 400 \f$, up to
  /// 2048 cells (16 KB) for large \f$ n \f$. A rebuild that needs more cells allocates a
  /// larger table and keeps the old ones until the object is destroyed, because a
  /// concurrent find() may still be reading them; with at most five sizes this stays
  /// below twice the largest table.
  ///
  /// ## Data ownership
  ///
  /// The object does **not** own the data. setup() stores pointers to the node count,
  /// to the pointer to the nodes, and to the curve flags; they must stay valid while the
  /// object is used. After changing the data call must_reset(): the table is rebuilt
  /// lazily by the next find().
  ///
  /// ## Boundary rules
  ///
  /// | Situation                      | Open curve                     | Closed curve                     |
  /// |--------------------------------|--------------------------------|----------------------------------|
  /// | \f$ X_0 \le x \le X_{n-1} \f$  | interval containing \f$ x \f$  | same                             |
  /// | \f$ x = X_{n-1} \f$            | last non-degenerate interval   | same (no wrapping)               |
  /// | \f$ x < X_0 \f$                | first non-degenerate interval  | \f$ x \f$ wrapped, then searched |
  /// | \f$ x > X_{n-1} \f$            | last non-degenerate interval   | \f$ x \f$ wrapped, then searched |
  ///
  /// Duplicated nodes are allowed. At a duplicated value the interval that starts at
  /// the last copy is returned, so a zero-length interval is never returned.
  ///
  /// ## Thread safety
  ///
  /// find() and must_reset() may be called concurrently from any number of threads.
  ///
  /// - find() takes no lock once the table is built. It reads the table optimistically
  ///   (seqlock) and retries in the rare case a rebuild is published meanwhile.
  /// - must_reset() only bumps an atomic counter. Every find() that starts after it
  ///   returns uses a table built after the call; the first such call rebuilds it under
  ///   a mutex while the others wait for the result.
  /// - The rebuild works on a private copy and publishes it with atomic stores, so a
  ///   search never reads a half-built table.
  ///
  /// @warning The object protects its own table, not the external data. Changing the
  ///          nodes, their count or the pointer to them while another thread is inside
  ///          find() is a data race: the caller must serialize such changes with the
  ///          searches, and call must_reset() afterwards. setup() rebinds the pointers
  ///          and must not run concurrently with find() either.
  ///
  /// ## Example
  ///
  /// @code{.cpp}
  /// std::string         name{ "curve" };
  /// std::vector<double> nodes{ 0.0, 0.5, 1.5, 3.0 };
  /// int                 n      = static_cast<int>( nodes.size() );
  /// double *            X      = nodes.data();
  /// bool                closed = false;
  /// bool                extend = true;
  ///
  /// Utils::SearchInterval<double, int> search;
  /// search.setup( &name, &n, &X, &closed, &extend );
  ///
  /// std::pair<int, double> q{ 0, 1.0 };  // q.second is the query point
  /// search.find( q );                    // q.first == 1, since X[1] <= 1.0 < X[2]
  /// @endcode
  ///
  /// @tparam real_type Floating-point type of the nodes and of the query point. It is
  ///                   stored in `std::atomic`; with GCC, `long double` is not lock-free
  ///                   and may require linking `-latomic`.
  /// @tparam integer   Signed integer type of the indices.
  ///
  /// @see Utils::search_interval in Utils_search_intervals.hh, a stateless search with a
  ///      similar purpose. The results differ on some boundary cases: for a closed curve
  ///      at \f$ x = X_{n-1} \f$ it wraps to \f$ X_0 \f$, and it may return zero-length
  ///      intervals at duplicated nodes.
  ///
  /// @par Reference
  /// D. E. Knuth, *The Art of Computer Programming, Vol. 3: Sorting and Searching*,
  /// 2nd ed., Addison-Wesley, 1998, Sec. 6.2.1.
  ///
  template <typename real_type = double, typename integer = int> class SearchInterval
  {
    static_assert( std::is_signed_v<integer>, "SearchInterval: integer must be a signed type" );

    /// Relative tolerance used by eps_x() to reject a degenerate node range.
    static constexpr real_type m_epsilon = real_type( 1e-10 );

    ///
    /// @brief Bracket `[LO, HI]` of node indices for one cell of the table.
    ///
    /// After the rebuild, for every \f$ x \f$ whose cell is this one:
    /// - \f$ X_{LO} \le x \f$;
    /// - \f$ x < X_{HI} \f$, or \f$ HI = n-1 \f$.
    ///
    struct alignas( 8 ) TableEntry
    {
      integer LO;  ///< Left end of the bracket.
      integer HI;  ///< Right end of the bracket.
    };

    /// @name External data (not owned, set by setup())
    /// @{
    string const * p_name             = nullptr;  ///< Curve name, used in error messages.
    integer *      p_npts             = nullptr;  ///< Number of nodes.
    real_type **   p_X                = nullptr;  ///< Pointer to the pointer to the sorted nodes.
    bool *         p_curve_is_closed  = nullptr;  ///< `true` for a periodic curve.
    bool *         p_curve_can_extend = nullptr;  ///< Extrapolation flag; stored, not used yet.
    /// @}

    ///
    /// @brief Storage of a published table.
    ///
    /// Never modified in size and never freed while the object lives, so find() can
    /// read it without lock even if a rebuild has meanwhile switched to a larger one.
    ///
    struct PublishedTable
    {
      integer                                 capacity;  ///< Number of cells that fit.
      std::unique_ptr<std::atomic<integer>[]> cells;     ///< `LO`, `HI` of cell i at 2i, 2i+1.

      /// @brief Allocates room for `cap` cells.
      /// @param cap Number of cells.
      explicit PublishedTable( integer cap )
        : capacity( cap ), cells( std::make_unique<std::atomic<integer>[]>( 2 * static_cast<std::size_t>( cap ) ) )
      {
      }
    };

    /// @name Work area of reset() (accessed only under #m_mutex)
    /// @{
    mutable integer                 m_table_size = 400;  ///< Number of cells.
    mutable real_type               m_x_min      = 0;    ///< \f$ X_0 \f$.
    mutable real_type               m_x_max      = 0;    ///< \f$ X_{n-1} \f$.
    mutable real_type               m_x_range    = 0;    ///< \f$ X_{n-1} - X_0 \f$.
    mutable real_type               m_dx         = 0;    ///< Cell width.
    mutable real_type               m_inv_dx     = 0;    ///< Reciprocal of the cell width.
    mutable std::vector<TableEntry> m_TABLE;             ///< One bracket per cell.
    /// @}

    /// @name Published table (read by find() without lock, written by publish())
    /// @{
    mutable std::atomic<integer>                    m_pub_table_size{ 0 };  ///< Number of cells.
    mutable std::atomic<real_type>                  m_pub_x_min{ 0 };       ///< \f$ X_0 \f$.
    mutable std::atomic<real_type>                  m_pub_x_max{ 0 };       ///< \f$ X_{n-1} \f$.
    mutable std::atomic<real_type>                  m_pub_x_range{ 0 };     ///< \f$ X_{n-1} - X_0 \f$.
    mutable std::atomic<real_type>                  m_pub_inv_dx{ 0 };      ///< Reciprocal of the cell width.
    mutable std::atomic<PublishedTable const *>     m_pub_buffer{ nullptr };  ///< Storage of the current table.
    /// @}

    /// Current and retired storages, smallest first (accessed only under #m_mutex).
    mutable std::vector<std::unique_ptr<PublishedTable>> m_buffers;

    /// @name Synchronization
    /// @{
    mutable std::mutex                 m_mutex;                  ///< Serializes setup() and the rebuilds.
    mutable std::atomic<std::uint64_t> m_seq{ 0 };               ///< Seqlock counter: odd while publishing.
    mutable std::atomic<std::uint64_t> m_reset_request{ 1 };     ///< Bumped by setup() and must_reset().
    mutable std::atomic<std::uint64_t> m_built_generation{ 0 };  ///< Value of #m_reset_request last built.
    /// @}

    ///
    /// @brief Relative tolerance at magnitude \f$ |x| \f$.
    ///
    /// @param x Reference value.
    /// @return  \f$ 10^{-10} |x| \f$.
    ///
    real_type eps_x( real_type x ) const noexcept { return m_epsilon * std::abs( x ); }

    ///
    /// @brief `true` if `v` is neither NaN nor infinite, also under `-ffast-math`.
    ///
    /// With `-ffast-math` (or `/fp:fast`) compilers assume that no NaN or infinity
    /// exists and may fold `std::isfinite` to `true`. For IEEE `float` and `double`
    /// the test therefore copies the bits out of memory and looks at the exponent.
    /// The value is taken by reference on purpose: clang marks floating-point
    /// parameters passed by value as "never NaN/Inf" under `-ffinite-math-only`,
    /// which would let it fold even the bit test. Other types use `std::isfinite`.
    ///
    /// @param v Value to test.
    /// @return  `false` for NaN and \f$ \pm\infty \f$.
    ///
    static bool is_finite( real_type const & v ) noexcept
    {
      using L = std::numeric_limits<real_type>;
      if constexpr ( L::radix == 2 && sizeof( real_type ) == 4 && L::digits == 24 )
      {
        std::uint32_t b;
        std::memcpy( &b, &v, sizeof b );
        return ( b & 0x7F800000u ) != 0x7F800000u;
      }
      else if constexpr ( L::radix == 2 && sizeof( real_type ) == 8 && L::digits == 53 )
      {
        std::uint64_t b;
        std::memcpy( &b, &v, sizeof b );
        return ( b & 0x7FF0000000000000ull ) != 0x7FF0000000000000ull;
      }
      else
      {
        return std::isfinite( v );
      }
    }

#ifndef NDEBUG
    ///
    /// @brief Consistency check of the lookup table (debug builds only).
    ///
    /// Verifies that
    /// 1. the table is not empty and every index lies in \f$ [0, n) \f$;
    /// 2. `LO <= HI` in every cell;
    /// 3. `LO` and `HI` are non-decreasing across cells;
    /// 4. the left edge of every cell lies in \f$ [X_{LO}, X_{HI}] \f$;
    /// 5. the first cell starts at node 0 and the last ends at node \f$ n-1 \f$.
    ///
    /// The first violation found is printed on `std::cout`.
    ///
    /// @param n Number of nodes.
    /// @return  `true` if every check passes.
    ///
    bool validate_tables( integer n ) const
    {
      real_type * X = *p_X;

      if ( m_table_size <= 0 )
      {
        std::cout << std::format( "ERROR: Table size is {}\n", m_table_size );
        return false;
      }

      // Range of every entry, and LO <= HI
      for ( integer i = 0; i < m_table_size; ++i )
      {
        if ( m_TABLE[i].LO < 0 || m_TABLE[i].LO >= n )
        {
          std::cout << std::format( "ERROR: m_TABLE[{}].LO = {} is out of range [0, {})\n", i, m_TABLE[i].LO, n );
          return false;
        }
        if ( m_TABLE[i].HI < 0 || m_TABLE[i].HI >= n )
        {
          std::cout << std::format( "ERROR: m_TABLE[{}].HI = {} is out of range [0, {})\n", i, m_TABLE[i].HI, n );
          return false;
        }
        if ( m_TABLE[i].LO > m_TABLE[i].HI )
        {
          std::cout << std::format(
            "ERROR: Invalid cell at i={}: m_TABLE[{}].LO={} > m_TABLE[{}].HI={}\n",
            i,
            i,
            m_TABLE[i].LO,
            i,
            m_TABLE[i].HI );
          return false;
        }
      }

      // Monotonicity across cells
      for ( integer i = 0; i < m_table_size - 1; ++i )
      {
        auto const & T  = m_TABLE[i];
        auto const & Tp = m_TABLE[i + 1];
        if ( T.LO > Tp.LO )
        {
          std::cout << std::format(
            "ERROR: LO not monotonic at i={}: m_TABLE[{}].LO={} > m_TABLE[{}].LO={}\n",
            i,
            i,
            T.LO,
            i + 1,
            Tp.LO );
          return false;
        }
        if ( T.HI > Tp.HI )
        {
          std::cout << std::format(
            "ERROR: HI not monotonic at i={}: m_TABLE[{}].HI={} > m_TABLE[{}].HI={}\n",
            i,
            i,
            T.HI,
            i + 1,
            Tp.HI );
          return false;
        }
      }

      // The left edge of each cell must lie inside its bracket
      for ( integer i = 0; i < m_table_size; ++i )
      {
        real_type    XX = m_x_min + static_cast<real_type>( i ) * m_dx;
        auto const & LO = m_TABLE[i].LO;
        auto const & HI = m_TABLE[i].HI;
        if ( XX < X[LO] || X[HI] < XX )
        {
          std::cout << std::format(
            "ERROR: at i={}\n"
            "  [0,n)         = [ 0, {} ]\n"
            "  [LO,HI]       = [ {}, {} ]\n"
            "  [X[LO],X[HI]] = [ {}, {} ]\n"
            "  X             = {}\n",
            i,
            m_table_size,
            LO,
            HI,
            X[LO],
            X[HI],
            XX );
          return false;
        }
      }

      // Coverage of the whole node range
      if ( m_TABLE[0].LO != 0 )
      {
        std::cout << std::format( "ERROR: m_TABLE[0].LO should be 0, but is {}\n", m_TABLE[0].LO );
        return false;
      }
      auto const & TE = m_TABLE.back();
      if ( TE.HI != n - 1 )
      {
        std::cout << std::format( "ERROR: m_TABLE[{}].HI should be {}, but is {}\n", m_table_size - 1, n - 1, TE.HI );
        return false;
      }
      return true;
    }
#endif

    ///
    /// @brief Rebuilds the lookup table from the current external data.
    ///
    /// 1. Choose the table size and the cell width from \f$ n \f$ and the node range.
    /// 2. Give every cell an initial bracket from the nodes that fall in it (or just
    ///    before it), then fill empty cells by forward (`LO`) and backward (`HI`)
    ///    propagation.
    /// 3. Widen each bracket until it satisfies the invariant of TableEntry: `LO` moves
    ///    left to a node strictly before the cell, `HI` moves right to a node strictly
    ///    after it. This step alone makes the table correct, whatever the initial guess.
    ///
    /// The result is left in the work area (#m_TABLE and the scalars); publish() makes
    /// it visible to find().
    ///
    /// @pre The caller holds #m_mutex.
    /// @post #m_TABLE satisfies the invariant of TableEntry.
    ///
    /// @throws Utils::Runtime_Error if \f$ n < 2 \f$, if the node range is degenerate
    ///         (\f$ X_{n-1} - X_0 \le 10^{-10} \max(|X_0|, |X_{n-1}|) \f$), if it overflows
    ///         or is too small to divide into cells (subnormal), or, in debug builds
    ///         only, if the nodes are not sorted or the table fails validate_tables().
    ///
    void reset() const
    {
      integer           n = *p_npts;
      real_type const * X = *p_X;

      Utils::Check( n >= 2, "SearchInterval::reset({}), need at least 2 points!", *p_name );

      // Table size: sqrt(n) log(n), clamped to [128, 2048]
      m_table_size = std::clamp<integer>( static_cast<integer>( std::log( n ) * std::sqrt( n ) ), 128, 2048 );

      m_TABLE.clear();
      m_TABLE.resize( m_table_size );

#ifndef NDEBUG
      for ( integer i = 1; i < n; ++i )
      {
        Utils::Check(
          X[i - 1] <= X[i],
          "SearchInterval::reset({}), X array not sorted at index {}: {} > {}",
          *p_name,
          i,
          X[i - 1],
          X[i] );
      }
#endif

      m_x_min   = X[0];
      m_x_max   = X[n - 1];
      m_x_range = m_x_max - m_x_min;

      // Reject a range that is zero or negligible relative to the node magnitude
      real_type eps = eps_x( std::max( std::abs( m_x_min ), std::abs( m_x_max ) ) );
      Utils::Check(
        m_x_range > eps,
        "SearchInterval::reset({}), degenerate range [{:.4g},{:.4g}]",
        *p_name,
        m_x_min,
        m_x_max );

      m_dx     = m_x_range / static_cast<real_type>( m_table_size );
      m_inv_dx = real_type( 1 ) / m_dx;

      // X[n-1] - X[0] can overflow (e.g. X = {-1e308, 1e308}); then inv_dx would be 0
      // and the cell computation below would convert NaN to an integer
      Utils::Check(
        is_finite( m_x_range ) && is_finite( m_inv_dx ) && m_inv_dx > 0,
        "SearchInterval::reset({}), range [{:.4g},{:.4g}] is not representable",
        *p_name,
        m_x_min,
        m_x_max );

      // -1 marks a cell without an initial bracket
      for ( auto & entry : m_TABLE )
      {
        entry.LO = -1;
        entry.HI = -1;
      }

      // Initial guess: each node updates its own cell and the cell just before it
      for ( integer k = 0; k < n; ++k )
      {
        real_type pos = ( X[k] - m_x_min ) * m_inv_dx;  // position in cell units, in [0, table_size]

        {
          integer i_cell = std::clamp<integer>( static_cast<integer>( std::floor( pos ) ), 0, m_table_size - 1 );
          auto &  T      = m_TABLE[i_cell];
          T.LO           = ( T.LO == -1 ) ? k : std::min( T.LO, k );
          T.HI           = ( T.HI == -1 ) ? k : std::max( T.HI, k );
        }
        {
          integer i_cell =
            std::clamp<integer>( static_cast<integer>( std::floor( pos - real_type( 0.1 ) ) ), 0, m_table_size - 1 );
          auto & T = m_TABLE[i_cell];
          T.LO     = ( T.LO == -1 ) ? k : std::min( T.LO, k );
          T.HI     = ( T.HI == -1 ) ? k : std::max( T.HI, k );
        }
      }

      // Fill empty cells: LO forward, HI backward
      integer L          = 0;
      m_TABLE.front().LO = L;
      for ( integer k = 1; k < m_table_size; ++k )
      {
        auto & LO = m_TABLE[k].LO;
        if ( LO == -1 )
          LO = L;
        else
          L = LO;
      }

      integer H         = n - 1;
      m_TABLE.back().HI = H;
      for ( integer k = m_table_size - 2; k >= 0; --k )
      {
        auto & HI = m_TABLE[k].HI;
        if ( HI == -1 )
          HI = H;
        else
          H = HI;
      }

      // Widen each bracket until the invariant of TableEntry holds
      for ( integer k = 0; k < m_table_size; ++k )
      {
        auto & LO = m_TABLE[k].LO;
        auto & HI = m_TABLE[k].HI;

        // LO: first node, going left, that lies strictly before cell k
        for ( integer j = LO; j >= 0; --j )
        {
          integer i_cell = static_cast<integer>( std::ceil( ( X[j] - m_x_min ) * m_inv_dx ) );
          LO             = j;
          if ( i_cell < k ) break;
        }

        // HI: first node, going right, that lies strictly after cell k
        for ( integer j = HI; j < n; ++j )
        {
          integer i_cell = static_cast<integer>( std::floor( ( X[j] - m_x_min ) * m_inv_dx ) );
          HI             = j;
          if ( i_cell > k ) break;
        }
      }

#ifndef NDEBUG
      if ( !validate_tables( n ) )
      {
        Utils::Check( false, "SearchInterval::reset({}), table validation failed!", *p_name );
      }
#endif
    }

    ///
    /// @brief Copies the work area into the published table (seqlock writer).
    ///
    /// The counter #m_seq is odd while the copy is in progress; find() retries any read
    /// that overlaps it. The copy is at most a few thousand atomic stores and cannot
    /// throw. The pointer to the storage is stored with release semantics, so a reader
    /// that loads it with acquire also sees the storage's capacity.
    ///
    /// @pre The caller holds #m_mutex, reset() has completed successfully and
    ///      `m_buffers.back()` has room for #m_table_size cells.
    ///
    void publish() const noexcept
    {
      PublishedTable & buf = *m_buffers.back();

      std::uint64_t const s = m_seq.load( std::memory_order_relaxed );
      m_seq.store( s + 1, std::memory_order_relaxed );
      std::atomic_thread_fence( std::memory_order_release );

      for ( integer i = 0; i < m_table_size; ++i )
      {
        buf.cells[2 * i].store( m_TABLE[i].LO, std::memory_order_relaxed );
        buf.cells[2 * i + 1].store( m_TABLE[i].HI, std::memory_order_relaxed );
      }
      m_pub_x_min.store( m_x_min, std::memory_order_relaxed );
      m_pub_x_max.store( m_x_max, std::memory_order_relaxed );
      m_pub_x_range.store( m_x_range, std::memory_order_relaxed );
      m_pub_inv_dx.store( m_inv_dx, std::memory_order_relaxed );
      m_pub_table_size.store( m_table_size, std::memory_order_relaxed );
      m_pub_buffer.store( &buf, std::memory_order_release );

      m_seq.store( s + 2, std::memory_order_release );
    }

    ///
    /// @brief Rebuilds and publishes the table if a reset was requested.
    ///
    /// Several threads may arrive here together after a must_reset(): the first one
    /// rebuilds, the others wait on the mutex and then find the work already done.
    /// The request counter is sampled before the rebuild, so a must_reset() that
    /// arrives during it triggers another rebuild on the next find().
    ///
    /// @throws Utils::Runtime_Error as reset(); the published table is then unchanged
    ///         and the next find() tries again.
    ///
    void rebuild() const
    {
      std::lock_guard<std::mutex> lock( m_mutex );
      std::uint64_t const         request = m_reset_request.load( std::memory_order_acquire );
      if ( request == m_built_generation.load( std::memory_order_relaxed ) ) return;

      reset();

      // Grow the storage if needed (power of two, so at most five sizes from 128 to
      // 2048). Older storages stay alive: a concurrent find() may still read them.
      if ( m_buffers.empty() || m_buffers.back()->capacity < m_table_size )
      {
        integer cap = 128;
        while ( cap < m_table_size ) cap *= 2;
        m_buffers.push_back( std::make_unique<PublishedTable>( cap ) );
      }
      publish();

      // The work area is not needed until the next rebuild
      m_TABLE.clear();
      m_TABLE.shrink_to_fit();

      m_built_generation.store( request, std::memory_order_release );
    }

  public:
    /// @name Construction
    /// @{

    /// Creates an empty object; call setup() before find().
    SearchInterval() = default;

    /// Not copyable: the object holds a mutex and pointers to external data.
    SearchInterval( SearchInterval const & ) = delete;
    /// Not copy-assignable.
    SearchInterval const & operator=( SearchInterval const & ) = delete;
    /// Not movable.
    SearchInterval( SearchInterval && ) = delete;
    /// Not move-assignable.
    SearchInterval & operator=( SearchInterval && ) = delete;

    /// @}

    ///
    /// @brief Connects the object to the external curve data.
    ///
    /// Only the pointers are stored; nothing is read until the next find(), which
    /// rebuilds the table.
    ///
    /// @param[in] name       Curve name, used in error messages.
    /// @param[in] n          Number of nodes.
    /// @param[in] X          Pointer to the pointer to the nodes, sorted in non-decreasing order.
    /// @param[in] is_closed  `true` if the curve is periodic.
    /// @param[in] can_extend Extrapolation flag. Stored but not used yet: open curves
    ///                       always extrapolate.
    ///
    /// @pre All pointers stay valid for as long as the object is used.
    /// @pre No other thread is inside find(): the pointers themselves are not atomic.
    ///
    void setup( string const * name, integer * n, real_type ** X, bool * is_closed, bool * can_extend )
    {
      std::lock_guard<std::mutex> lock( m_mutex );
      p_name             = name;
      p_npts             = n;
      p_X                = X;
      p_curve_is_closed  = is_closed;
      p_curve_can_extend = can_extend;
      m_reset_request.fetch_add( 1, std::memory_order_release );
    }

    ///
    /// @brief Finds the interval that contains a query point.
    ///
    /// On return `res.first` is the largest \f$ i \in [0, n-2] \f$ with
    /// \f$ X_i \le x < X_{i+1} \f$, adjusted by the boundary rules of the class
    /// description. If the curve is closed and \f$ x \f$ lies outside
    /// \f$ [X_0, X_{n-1}] \f$, `res.second` is replaced by the equivalent point inside.
    /// The first call after setup() or must_reset() rebuilds the table.
    ///
    /// @param[in,out] res  In: `res.second` is the query point \f$ x \f$ (`res.first` is
    ///                     ignored). Out: `res.first` is the interval index, `res.second`
    ///                     the query point, possibly wrapped.
    ///
    /// @pre setup() has been called and the nodes are sorted. The range must satisfy
    ///      \f$ X_{n-1} - X_0 > 10^{-10} \max(|X_0|, |X_{n-1}|) \f$ (relative test: small
    ///      nodes such as `{0, 1e-11}` are accepted, `{1, 1 + 1e-11}` is not) and must not
    ///      be subnormal.
    /// @post \f$ 0 \le \f$ `res.first` \f$ \le n-2 \f$ and
    ///       \f$ X_{\text{res.first}} < X_{\text{res.first}+1} \f$. For a closed curve
    ///       `res.second` lies in \f$ [X_0, X_{n-1}] \f$.
    /// @post If an exception is thrown, `res` is left unchanged.
    ///
    /// @throws Utils::Runtime_Error if \f$ n < 2 \f$, if \f$ x \f$ is NaN or infinite (also
    ///         for open curves, where earlier versions extrapolated), if wrapping
    ///         \f$ x \f$ on a closed curve overflows, or if the rebuild fails (see reset()).
    ///
    /// @note Takes no lock while the table is current, so concurrent calls do not
    ///       contend. The first calls after must_reset() wait on the mutex for the
    ///       rebuild, and a call that overlaps the publication of a new table spins
    ///       briefly until it is complete.
    ///
    /// @par Complexity
    /// \f$ O(1) \f$ for the cell lookup plus \f$ O(\log(HI - LO + 1)) \f$ for the binary
    /// search: \f$ O(\log(n / \text{table\_size})) \f$ for roughly uniform nodes.
    ///
    void find( std::pair<integer, real_type> & res ) const
    {
      // Lazy rebuild after setup() or must_reset()
      if ( m_reset_request.load( std::memory_order_acquire ) != m_built_generation.load( std::memory_order_acquire ) )
        rebuild();

      integer const n = *p_npts;
      Utils::Check( n >= 2, "SearchInterval::find({}), need at least 2 points, n = {}", *p_name, n );

      // Work on local copies: res is written only on success
      real_type const x0 = res.second;
      real_type       x  = x0;  // query point, wrapped if closed
      integer         pos;      // interval index

      // A NaN or infinite query has no meaningful interval
      Utils::Check( is_finite( x0 ), "SearchInterval::find({}), x = {} is not finite", *p_name, x0 );

      real_type const * X = *p_X;

      enum class Where
      {
        inside,
        left,
        right,
        overflow  // closed curve: x - x_min is not representable
      };

      // ---- Optimistic read of the published table (seqlock reader) ----------
      // Everything read here may belong to a table being replaced; nothing is used
      // until the sequence check below confirms it is a consistent snapshot.
      Where   where = Where::inside;
      integer k_LO  = 0;
      integer k_HI  = 0;
      for ( ;; )
      {
        std::uint64_t const s1 = m_seq.load( std::memory_order_acquire );
        if ( s1 & 1 )
        {
          std::this_thread::yield();  // a rebuild is being published
          continue;
        }

        real_type const x_min   = m_pub_x_min.load( std::memory_order_relaxed );
        real_type const x_max   = m_pub_x_max.load( std::memory_order_relaxed );
        real_type const x_range = m_pub_x_range.load( std::memory_order_relaxed );
        real_type const inv_dx  = m_pub_inv_dx.load( std::memory_order_relaxed );
        integer const   ts      = m_pub_table_size.load( std::memory_order_relaxed );

        PublishedTable const * const buf = m_pub_buffer.load( std::memory_order_acquire );

        // ---- Out-of-range query -----------------------------------------------
        x     = x0;
        where = Where::inside;
        if ( x >= x_min && x <= x_max )
        {
          // in range: nothing to do
        }
        else if ( *p_curve_is_closed )
        {
          // x - x_min overflows only if the signs differ and |x| + |x_min| exceeds the
          // largest finite value. Test it without producing an infinity, so that the
          // check also survives -ffast-math.
          if ( ( x < 0 ) != ( x_min < 0 ) &&
               std::abs( x ) > std::numeric_limits<real_type>::max() - std::abs( x_min ) )
            where = Where::overflow;
        }
        else
        {
          where = x < x_min ? Where::left : Where::right;
        }

        if ( where == Where::inside && !( x >= x_min && x <= x_max ) )
        {
          // Periodic curve: map x into [x_min, x_max)
          real_type t = std::fmod( x - x_min, x_range );
          if ( t < 0 ) t += x_range;  // fmod keeps the sign of its first argument
          // t + x_min can round one ulp above x_max: keep x inside the range
          x = std::min( x_min + t, x_max );
        }

        // ---- Cell lookup ------------------------------------------------------
        if ( where == Where::inside )
        {
          // Clamp before converting: on a torn read c may be anything, NaN included
          real_type const c      = std::floor( ( x - x_min ) * inv_dx );
          // On a torn read ts may belong to a larger table than buf: bound by both
          integer const i_last = std::min( ts, buf->capacity ) - 1;
          integer const i_cell = c >= 0 ? ( c < real_type( i_last ) ? static_cast<integer>( c ) : i_last ) : 0;
          k_LO                 = buf->cells[2 * i_cell].load( std::memory_order_relaxed );
          k_HI                 = buf->cells[2 * i_cell + 1].load( std::memory_order_relaxed );
        }

        std::atomic_thread_fence( std::memory_order_acquire );
        if ( m_seq.load( std::memory_order_relaxed ) == s1 ) break;  // consistent snapshot
      }

      // Wrapping a closed curve computes x - x_min, which can overflow for a finite x
      Utils::Check(
        where != Where::overflow && is_finite( x ),
        "SearchInterval::find({}), x = {} cannot be wrapped",
        *p_name,
        x0 );

      if ( where == Where::left )
      {
        // Open curve, left of the range: first non-degenerate interval
        pos = 0;
        while ( pos < n - 2 && X[pos + 1] <= X[pos] ) ++pos;
        res.first = pos;
        return;
      }
      if ( where == Where::right )
      {
        // Open curve, right of the range: last non-degenerate interval
        pos = n - 2;
        while ( pos > 0 && X[pos + 1] <= X[pos] ) --pos;
        res.first = pos;
        return;
      }

      // Defensive: keep the search inside X even if n shrank without must_reset()
      k_HI = std::min<integer>( k_HI, n - 1 );
      k_LO = std::min<integer>( k_LO, k_HI );

      // ---- Binary search: largest k with X[k] <= x ---------------------------
      // Invariant: X[k_LO] <= x < X[k_HI], except when k_HI == n-1 and x == X[n-1]
      while ( k_HI > k_LO + 1 )
      {
        integer k_M = k_LO + ( k_HI - k_LO ) / 2;
        if ( x < X[k_M] )
          k_HI = k_M;
        else
          k_LO = k_M;
      }

      pos = std::clamp<integer>( k_LO, 0, n - 2 );

      // Only when x == X[n-1] and the last nodes are duplicated:
      // step back to the last non-degenerate interval
      while ( pos > 0 && X[pos + 1] <= X[pos] ) --pos;

      res.first  = pos;
      res.second = x;
    }

    ///
    /// @brief Marks the table as stale after a change of the external data.
    ///
    /// The rebuild is deferred to the next find(): every find() that starts after this
    /// call returns uses a table built from the data as they are at that moment.
    ///
    /// @note Lock-free and wait-free; safe to call while other threads are inside find().
    ///
    void must_reset() noexcept { m_reset_request.fetch_add( 1, std::memory_order_release ); }
  };

}  // namespace Utils

#endif  // UTILS_SEARCH_INTERVALS2_HH

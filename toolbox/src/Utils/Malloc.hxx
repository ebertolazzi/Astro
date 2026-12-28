/*--------------------------------------------------------------------------*\
 |                                                                          |
 |  Copyright (C) 2020                                                      |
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

//
// file: Malloc.hxx
//

/*\
:|:    ____            _       _             __
:|:   / ___| _     _  (_)_ __ | |_ ___ _ __ / _| __ _  ___ ___
:|:  | |   _| |_ _| |_| | '_ \| __/ _ \ '__| |_ / _` |/ __/ _ \
:|:  | |__|_   _|_   _| | | | | ||  __/ |  |  _| (_| | (_|  __/
:|:   \____||_|   |_| |_|_| |_|\__\___|_|  |_|  \__,_|\___\___|
\*/

#pragma once

#ifndef UTILS_MALLOC_HXX
#define UTILS_MALLOC_HXX

#include <stdexcept>

namespace Utils
{

  using std::cerr;
  using std::exception;
  using std::exit;
  using std::int64_t;
  using std::lock_guard;
  using std::mutex;
  using std::runtime_error;
  using std::size_t;
  using std::string;
  using std::string_view;

  //! Global mutex for thread-safe memory operations.
  inline std::mutex MallocMutex;

  //! Global variables for tracking memory allocation statistics.
  inline int64_t CountAlloc            = 0;
  inline int64_t CountFreed            = 0;
  inline int64_t AllocatedBytes        = 0;
  inline int64_t MaximumAllocatedBytes = 0;
  inline bool    MallocDebug           = false;

  //! Convert a byte count to a compact human-readable representation.
  /*!
   * \tparam INT Integral type used to represent the byte count.
   *
   * \param nb Number of bytes.
   *
   * \return A string representing the byte count using binary units:
   *         bytes, KiB, MiB, or GiB.
   *
   * \note One KiB is 1024 bytes, one MiB is 1024 KiB, and one GiB is
   *       1024 MiB.
   *
   * \note Negative values, when a signed integer type is used, are not
   *       meaningful and are rejected.
   */
  template <std::integral INT> inline std::string out_bytes( INT nb )
  {
    if constexpr ( std::signed_integral<INT> )
    {
      if ( nb < 0 ) return std::format( "{} bytes", nb );
    }

    using uint_type = std::make_unsigned_t<INT>;

    uint_type const n = static_cast<uint_type>( nb );

    constexpr uint_type K = 1024;
    constexpr uint_type M = K * K;
    constexpr uint_type G = M * K;

    if ( n >= G )
    {
      uint_type const gb = n / G;
      uint_type const mb = ( n % G ) / M;
      return std::format( "{} GiB (+{} MiB)", gb, mb );
    }

    if ( n >= M )
    {
      uint_type const mb = n / M;
      uint_type const kb = ( n % M ) / K;
      return std::format( "{} MiB (+{} KiB)", mb, kb );
    }

    if ( n >= K )
    {
      uint_type const kb = n / K;
      uint_type const b  = n % K;
      return std::format( "{} KiB (+{} bytes)", kb, b );
    }

    return std::format( "{} bytes", n );
  }

  /*\
  :|:   __  __       _ _
  :|:  |  \/  | __ _| | | ___   ___
  :|:  | |\/| |/ _` | | |/ _ \ / __|
  :|:  | |  | | (_| | | | (_) | (__
  :|:  |_|  |_|\__,_|_|_|\___/ \___|
  \*/

  //! Class for dynamic memory allocation of objects.
  /*!
   * This class provides custom memory management utilities for allocating,
   * freeing, and managing dynamic memory for objects of type `T`.
   *
   * \tparam T The type of objects to allocate.
   */
  template <typename T> class Malloc
  {
  public:
    //! Type alias for the type of objects managed by this allocator.
    using valueType = T;

  private:
    string      m_name;                          //!< Name identifier for the allocated memory.
    size_t      m_num_total_values   = 0;        //!< Total number of objects allocated.
    size_t      m_num_total_reserved = 0;        //!< Total reserved space.
    size_t      m_num_allocated      = 0;        //!< Number of currently allocated objects.
    valueType * m_p_memory           = nullptr;  //!< Pointer to the allocated memory.

    //! Internal method to allocate memory for a specified number of objects.
    void allocate_internal( size_t n )
    {
      try
      {
        // guard against overflow of `n + n/8` and of the byte count
        size_t const max_values{ std::numeric_limits<size_t>::max() / sizeof( T ) };
        if ( n > max_values - ( max_values >> 3 ) ) throw std::bad_alloc();

        size_t const new_reserved{ n + ( n >> 3 ) };  // 12% more values

        // IMPORTANT: allocate FIRST.  If `new T[]` (or a constructor of `T`)
        // throws, the object must be left in its previous consistent state:
        // releasing the old buffer before a successful allocation leaves
        // `m_p_memory` dangling and the destructor frees it a second time.
        valueType * new_memory{ new T[new_reserved] };

        size_t const old_nb{ m_num_total_reserved * sizeof( T ) };
        size_t const nb{ new_reserved * sizeof( T ) };

        bool const had_memory{ m_p_memory != nullptr };
        delete[] m_p_memory;
        m_p_memory           = new_memory;
        m_num_total_reserved = new_reserved;

        {
          lock_guard lock( Utils::MallocMutex );
          if ( had_memory )
          {
            ++CountFreed;
            AllocatedBytes -= static_cast<int64_t>( old_nb );
          }
          ++CountAlloc;
          AllocatedBytes += static_cast<int64_t>( nb );
          if ( MaximumAllocatedBytes < AllocatedBytes ) MaximumAllocatedBytes = AllocatedBytes;
        }

        if ( MallocDebug ) std::cerr << std::format( "Allocating {} for {}\n", out_bytes( nb ), m_name );
      }
      catch ( exception const & exc )
      {
        string const reason =
          std::format( "Memory allocation failed: {}\nTry to allocate {} bytes for {}\n", exc.what(), n, m_name );
        throw runtime_error( reason );
      }
      catch ( ... )
      {
        string const reason = std::format( "Memory allocation failed for {}: memory exausted\n", m_name );
        throw runtime_error( reason );
      }
      m_num_total_values = n;
      m_num_allocated    = 0;
    }

    //! Handle memory exhaustion errors.
    void memory_exausted( size_t sz )
    {
      string const reason = std::format( "Malloc<{}>::operator () ({}) -- Memory EXAUSTED\n", m_name, sz );
      std::cerr << reason;
      exit( EXIT_FAILURE );
    }

    //! Handle errors when attempting to pop more than allocated.
    void pop_exausted( size_t sz )
    {
      string const reason = std::format( "Malloc<{}>::pop({}) -- Not enough element on Stack\n", m_name, sz );
      std::cerr << reason;
      exit( EXIT_FAILURE );
    }

  public:
    //! Copy constructor is deleted.
    Malloc( Malloc<T> const & ) = delete;

    //! Assignment operator is deleted.
    Malloc<T> const & operator=( Malloc<T> const & ) = delete;

    //! Constructor.
    /*!
     * \param name A string identifier for the allocated memory block.
     */
    explicit Malloc( string name ) : m_name( std::move( name ) ) {}

    //! Destructor.
    /*!
     * Frees the allocated memory.
     */
    ~Malloc() { hard_free(); }

    //! Allocate memory for `n` objects, error if already allocated.
    /*!
     * \param n Number of objects to allocate.
     */
    void allocate( size_t n )
    {
      if ( m_num_allocated != 0 )
      {
        std::cerr << std::format(
          "Malloc[{}]::allocate( {} ), try to allocate already allocated memory!\n",
          m_name,
          n );
        exit( EXIT_FAILURE );
      }
      if ( n > m_num_total_reserved ) allocate_internal( n );
      m_num_total_values = n;
    }

    //! Generic-integer overload of allocate(size_t).
    /*!
     * \tparam T2 Integral type of `n`.
     * \param n Number of objects to allocate.
     */
    template <typename T2> void allocate( T2 n )
    {
      static_assert( std::is_integral<T2>::value, "allocate() accepts only integral types!" );
      allocate( static_cast<size_t>( n ) );
    }

    //! Reallocate memory for `n` objects, even if already allocated.
    /*!
     * \param n Number of objects to reallocate.
     */
    void reallocate( size_t n )
    {
      if ( n > m_num_total_reserved ) allocate_internal( n );
      m_num_total_values = n;
      m_num_allocated    = 0;
    }

    //! Generic-integer overload of reallocate(size_t).
    /*!
     * \tparam T2 Integral type of `n`.
     * \param n Number of objects to reallocate.
     */
    template <typename T2> void reallocate( T2 n )
    {
      static_assert( std::is_integral<T2>::value, "reallocate() accepts only integral types!" );
      reallocate( static_cast<size_t>( n ) );
    }

    //! Free memory without deallocating the pointer.
    void free() { m_num_total_values = m_num_allocated = 0; }

    //! Free memory and deallocate the pointer.
    void hard_free()
    {
      if ( m_p_memory != nullptr )
      {
        size_t nb;
        {
          lock_guard lock( Utils::MallocMutex );
          nb = m_num_total_reserved * sizeof( T );
          ++CountFreed;
          AllocatedBytes -= nb;
        }

        if ( MallocDebug ) std::cerr << std::format( "Freeing {} for {}\n", out_bytes( nb ), m_name );

        delete[] m_p_memory;
        m_p_memory           = nullptr;
        m_num_total_values   = 0;
        m_num_total_reserved = 0;
        m_num_allocated      = 0;
      }
    }

    //! Get the number of allocated objects.
    /*!
     * \return Number of currently allocated objects.
     */
    size_t size() const { return m_num_total_values; }

    //! Allocate memory for `sz` objects and return the pointer.
    /*!
     * \param sz Number of objects to allocate.
     * \return Pointer to the allocated memory.
     */
    T * operator()( size_t sz )
    {
      // check BEFORE incrementing: `m_num_allocated + sz` may wrap around
      // and silently accept an out-of-buffer request
      if ( sz > m_num_total_values - m_num_allocated ) memory_exausted( sz );
      size_t offs = m_num_allocated;
      m_num_allocated += sz;
      return m_p_memory + offs;
    }

    //! Generic-integer overload of operator()(size_t).
    /*!
     * \tparam T2 Integral type of `sz`.
     * \param sz Number of objects to allocate.
     * \return Pointer to the allocated memory.
     */
    template <typename T2> T * operator()( T2 sz )
    {
      static_assert( std::is_integral<T2>::value, "operator() accepts only integral types!" );
      return ( *this )( static_cast<size_t>( sz ) );
    }

    //! Free memory for `sz` objects.
    /*!
     * \param sz Number of objects to free.
     */
    void pop( size_t sz )
    {
      if ( sz > m_num_allocated ) pop_exausted( sz );
      m_num_allocated -= sz;
    }

    //! Generic-integer overload of pop(size_t).
    /*!
     * \tparam T2 Integral type of `n`.
     * \param n Number of objects to free.
     */
    template <typename T2> void pop( T2 n )
    {
      static_assert( std::is_integral<T2>::value, "pop() accepts only integral types!" );
      pop( static_cast<size_t>( n ) );
    }

    //! Allocate memory for `n` objects.
    /*!
     * \param n Number of objects to allocate.
     * \return Pointer to the allocated memory.
     */
    T * malloc( size_t n )
    {
      if ( m_num_allocated != 0 )
      {
        std::cerr << std::format( "Malloc[{}]::malloc( {} ), try to allocate already allocated memory!\n", m_name, n );
        exit( EXIT_FAILURE );
      }
      if ( n > m_num_total_reserved ) allocate_internal( n );
      m_num_total_values = n;
      m_num_allocated    = n;
      return m_p_memory;
    }

    //! Generic-integer overload of malloc(size_t).
    /*!
     * \tparam T2 Integral type of `n`.
     * \param n Number of objects to allocate.
     * \return Pointer to the allocated memory.
     */
    template <typename T2> T * malloc( T2 n )
    {
      static_assert( std::is_integral<T2>::value, "malloc() accepts only integral types!" );
      return malloc( static_cast<size_t>( n ) );
    }

    //! Reallocate memory for `n` objects.
    /*!
     * \param n Number of objects to reallocate.
     * \return Pointer to the reallocated memory.
     */
    T * realloc( size_t n )
    {
      if ( n > m_num_total_reserved ) allocate_internal( n );
      m_num_total_values = n;
      m_num_allocated    = n;
      return m_p_memory;
    }

    //! Generic-integer overload of realloc(size_t).
    /*!
     * \tparam T2 Integral type of `n`.
     * \param n Number of objects to reallocate.
     * \return Pointer to the reallocated memory.
     */
    template <typename T2> T * realloc( T2 n )
    {
      static_assert( std::is_integral<T2>::value, "realloc() accepts only integral types!" );
      return realloc( static_cast<size_t>( n ) );
    }

    //! Check if the memory is fully allocated.
    /*!
     * \return `true` if all memory is allocated, `false` otherwise.
     */
    bool is_empty() const { return m_num_allocated >= m_num_total_values; }

    //! Ensure that memory is fully used.
    /*!
     * \param where Identifier for where the check is performed.
     */
    void must_be_empty( string_view where ) const
    {
      if ( m_num_allocated < m_num_total_values )
      {
        string const tmp = std::format(
          "in {} {}: not fully used!\nUnused: {} values\n",
          m_name,
          where,
          m_num_total_values - m_num_allocated );
        std::cerr << tmp;
      }
      if ( m_num_allocated > m_num_total_values )
      {
        string const tmp = std::format(
          "in {} {}: too much used!\nMore used: {} values\n",
          m_name,
          where,
          m_num_allocated - m_num_total_values );
        std::cerr << tmp;
      }
    }

    //! Get memory allocation information.
    /*!
     * \param where Identifier for where the information is retrieved.
     * \return A string containing information about memory allocation.
     */
    string info( string_view where ) const
    {
      std::size_t diff = m_num_allocated > m_num_total_values ? m_num_allocated - m_num_total_values
                                                              : m_num_total_values - m_num_allocated;
      return std::format(
        "in {} {}\n"
        "Allocated:  {}\n"
        "Reserved:   {}\n"
        "Difference: {} [|A-R|]\n",
        m_name,
        where,
        m_num_allocated,
        m_num_total_values,
        diff );
    }
  };

  /*\
  :|:   __  __       _ _            _____ _              _
  :|:  |  \/  | __ _| | | ___   ___|  ___(_)_  _____  __| |
  :|:  | |\/| |/ _` | | |/ _ \ / __| |_  | \ \/ / _ \/ _` |
  :|:  | |  | | (_| | | | (_) | (__|  _| | |>  <  __/ (_| |
  :|:  |_|  |_|\__,_|_|_|\___/ \___|_|   |_/_/\_\___|\__,_|
  \*/

  //! Class for fixed-size memory allocation of objects.
  /*!
   * This class manages memory for a fixed number of objects of type `T`.
   *
   * \tparam T The type of objects to allocate.
   * \tparam mem_size The fixed size of memory to allocate.
   */
  template <typename T, std::size_t mem_size> class MallocFixed
  {
  public:
    //! Type alias for the type of objects managed by this allocator.
    using valueType = T;

  private:
    string    m_name;               //!< Name identifier for the allocated memory.
    size_t    m_num_allocated = 0;  //!< Number of currently allocated objects.
    valueType m_data[mem_size];     //!< Array to store objects of type `T`.

    //! Handle memory exhaustion errors for fixed allocator.
    void memory_exausted( size_t sz )
    {
      string const reason = std::format( "MallocFixed<{}>::operator () ({}) -- Memory EXAUSTED\n", m_name, sz );
      std::cerr << reason;
      exit( EXIT_FAILURE );
    }

    //! Handle errors when attempting to pop more than allocated for fixed allocator.
    void pop_exausted( size_t sz )
    {
      string const reason = std::format( "MallocFixed<{}>::pop({}) -- Not enough element on Stack\n", m_name, sz );
      std::cerr << reason;
      exit( EXIT_FAILURE );
    }

  public:
    //! Copy constructor is deleted.
    MallocFixed( MallocFixed<T, mem_size> const & ) = delete;  // blocco costruttore di copia

    //! Assignment operator is deleted.
    MallocFixed<T, mem_size> const & operator=( MallocFixed<T, mem_size> const & ) = delete;  // blocco copia

    //! Constructor.
    /*!
     * \param name A string identifier for the allocated memory block.
     */
    explicit MallocFixed( string name ) : m_name( std::move( name ) ) {}

    //! Destructor.
    ~MallocFixed() = default;

    //! Free memory without deallocating the pointer.
    void free() { m_num_allocated = 0; }

    //! Get the number of allocated objects.
    /*!
     * \return Number of objects that can be allocated.
     */
    static size_t size() { return mem_size; }

    //! Allocate memory for `sz` objects and return the pointer.
    /*!
     * \param sz Number of objects to allocate.
     * \return Pointer to the allocated memory.
     */
    T * operator()( size_t sz )
    {
      // check BEFORE incrementing: `m_num_allocated + sz` may wrap around
      if ( sz > mem_size - m_num_allocated ) memory_exausted( sz );
      size_t offs = m_num_allocated;
      m_num_allocated += sz;
      return m_data + offs;
    }

    //! Free memory for `sz` objects.
    /*!
     * \param sz Number of objects to free.
     */
    void pop( size_t sz )
    {
      if ( sz > m_num_allocated ) pop_exausted( sz );
      m_num_allocated -= sz;
    }

    //! Check if the memory is fully allocated.
    /*!
     * \return `true` if all memory is allocated, `false` otherwise.
     */
    bool is_empty() const { return m_num_allocated >= mem_size; }
  };

}  // namespace Utils

#endif  // UTILS_MALLOC_HXX
//
// eof: Malloc.hxx
//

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
// file: ThreadUtils.hxx (header-only)
//

namespace Utils
{

  /*!
   * \addtogroup THREAD
   * @{
   */

#ifdef UTILS_OS_WINDOWS
#define UTILS_SEMAPHORE Utils::WinSemaphore
#define UTILS_MUTEX Utils::WinCriticalSection
#define UTILS_SPINLOCK Utils::WinCriticalSection
#define UTILS_BARRIER Utils::WinBarrier

  class WinMutex
  {
    HANDLE m_mutex;

  public:
    WinMutex() : m_mutex( NULL )
    {
      m_mutex = CreateMutex(
        NULL,   // no security descriptor
        FALSE,  // mutex not owned
        NULL    // object name
      );
      Utils::Check( m_mutex != NULL, "WinMutex(): error: {}.\n", GetLastError() );
    }

    ~WinMutex()
    {
      if ( m_mutex ) CloseHandle( m_mutex );
    }

    void lock()
    {
      DWORD res = WaitForSingleObject( m_mutex, INFINITE );
      Utils::Check( res == WAIT_OBJECT_0, "WinMutex::lock, WAIT_TIMEOUT" );
    }

    void unlock()
    {
      // ReleaseMutex returns a BOOL (nonzero on success), NOT a wait status:
      // comparing it with WAIT_OBJECT_0 (== 0) inverts success and failure
      BOOL res = ReleaseMutex( m_mutex );
      Utils::Check( res != FALSE, "WinMutex::unlock, ReleaseMutex failed: {}.\n", GetLastError() );
    }
  };

  class WinCriticalSection
  {
    CRITICAL_SECTION m_critical;

  public:
    WinCriticalSection() { InitializeCriticalSection( &m_critical ); }
    ~WinCriticalSection() { DeleteCriticalSection( &m_critical ); }
    void lock() { EnterCriticalSection( &m_critical ); }
    void unlock() { LeaveCriticalSection( &m_critical ); }
    bool try_lock() { return TryEnterCriticalSection( &m_critical ) ? true : false; }
    void wait()
    {
      lock();
      unlock();
    }
    CRITICAL_SECTION const & data() const { return m_critical; }
    CRITICAL_SECTION &       data() { return m_critical; }
  };

  class WinSemaphore
  {
    bool               m_is_red;
    WinCriticalSection m_critical;
    CONDITION_VARIABLE m_condition;
    unsigned           m_waiting_green;
    unsigned           m_waiting_red;

    void notify_one() noexcept { WakeConditionVariable( &m_condition ); }
    void notify_all() noexcept { WakeAllConditionVariable( &m_condition ); }
    void wait_cond() noexcept { SleepConditionVariableCS( &m_condition, &m_critical.data(), INFINITE ); }

  public:
    WinSemaphore() : m_is_red( false ), m_waiting_green( 0 ), m_waiting_red( 0 )
    { InitializeConditionVariable( &m_condition ); }

    ~WinSemaphore() {}

    // NOTE: the waiter counters are shared state and must be read inside the
    // critical section.  Moreover a single condition variable is shared by the
    // red and the green waiters, so notify_one may wake the wrong kind of
    // waiter and lose the wakeup: always notify_all.
    void green() noexcept
    {
      bool wake;
      m_critical.lock();
      m_is_red = false;
      wake     = ( m_waiting_green + m_waiting_red ) > 0;
      m_critical.unlock();
      if ( wake ) notify_all();
    }

    void red() noexcept
    {
      bool wake;
      m_critical.lock();
      m_is_red = true;
      wake     = ( m_waiting_green + m_waiting_red ) > 0;
      m_critical.unlock();
      if ( wake ) notify_all();
    }

    void wait()
    {
      m_critical.lock();
      ++m_waiting_green;
      while ( m_is_red ) wait_cond();
      --m_waiting_green;
      m_critical.unlock();
    }

    void wait_red()
    {
      m_critical.lock();
      ++m_waiting_red;
      while ( !m_is_red ) wait_cond();
      --m_waiting_red;
      m_critical.unlock();
    }
  };

  class WinBarrier
  {
    int                m_to_be_done;
    WinCriticalSection m_critical;
    CONDITION_VARIABLE m_condition;

    void notify_all() noexcept { WakeAllConditionVariable( &m_condition ); }
    void wait_cond() noexcept { SleepConditionVariableCS( &m_condition, &m_critical.data(), INFINITE ); }

  public:
    WinBarrier() : m_to_be_done( 0 ) {}

    void setup( int nthreads ) { m_to_be_done = nthreads; }

    void count_down()
    {
      m_critical.lock();
      if ( --m_to_be_done <= 0 ) notify_all();
      m_critical.unlock();
    }

    void wait()
    {
      m_critical.lock();
      while ( m_to_be_done > 0 ) wait_cond();
      m_critical.unlock();
    }

    void count_down_and_wait()
    {
      m_critical.lock();
      if ( --m_to_be_done <= 0 ) { notify_all(); }
      else
      {
        while ( m_to_be_done > 0 ) wait_cond();
      }
      m_critical.unlock();
    }
  };

#else
//! Semaphore type of the platform (here Utils::SimpleSemaphore).
#define UTILS_SEMAPHORE Utils::SimpleSemaphore
//! Mutex type of the platform (here `std::mutex`).
#define UTILS_MUTEX std::mutex
//! Spin-lock type of the platform (here Utils::SpinLock).
#define UTILS_SPINLOCK Utils::SpinLock
//! Barrier type of the platform (here Utils::Barrier).
#define UTILS_BARRIER Utils::Barrier
#endif

  /*\
   |   ___      _      _            _
   |  / __|_ __(_)_ _ | |   ___  __| |__
   |  \__ \ '_ \ | ' \| |__/ _ \/ _| / /
   |  |___/ .__/_|_||_|____\___/\__|_\_\
   |      |_|
  \*/

  //! Simple spin lock based on an atomic flag; waiting threads yield the CPU.
  class SpinLock
  {
  private:
    std::atomic<bool> m_lock;

  public:
    SpinLock() : m_lock( false ) {}
    SpinLock( SpinLock const & ) = delete;
    ~SpinLock()                  = default;

    //! Block (yielding) until the lock is released, without acquiring it.
    void wait()
    {
      while ( m_lock.load( std::memory_order_acquire ) ) std::this_thread::yield();
    }

    //! Acquire the lock, yielding the CPU while it is held by another thread.
    void lock()
    {
      while ( m_lock.exchange( true, std::memory_order_acquire ) ) std::this_thread::yield();
    }

    //! Try to acquire the lock without blocking.
    /*!
     * \return `true` if the lock has been acquired, `false` if it was already held.
     */
    bool try_lock() { return !m_lock.exchange( true, std::memory_order_acquire ); }

    //! Release the lock.
    void unlock() { m_lock.store( false, std::memory_order_release ); }
  };

  /*\
   |   ___      _      _            _     _                  _
   |  / __|_ __(_)_ _ | |   ___  __| |__ | |__  __ _ _ _ _ _(_)___ _ _
   |  \__ \ '_ \ | ' \| |__/ _ \/ _| / / | '_ \/ _` | '_| '_| / -_) '_|
   |  |___/ .__/_|_||_|____\___/\__|_\_\_|_.__/\__,_|_| |_| |_\___|_|
   |      |_|                         |___|
  \*/

  //! Reusable barrier that spins (yielding the CPU) until all threads have arrived.
  class SpinLock_barrier
  {
  private:
    std::atomic<unsigned> m_count;
    std::atomic<unsigned> m_generation;
    unsigned              m_count_reset_value;

    //! Release the barrier.  Called by the LAST thread of the round only.
    /*!
     * `fetch_sub` returning 1 identifies a single thread, so no
     * compare-and-exchange is needed (and a `compare_exchange_weak` tried
     * once may fail spuriously, leaving the barrier stuck forever).
     * The counter must be reset BEFORE publishing the new generation,
     * otherwise a thread of the next round can decrement the stale zero
     * and wrap it around.
     */
    void release()
    {
      unsigned const gen{ m_generation.load( std::memory_order_relaxed ) };
      m_count.store( m_count_reset_value, std::memory_order_relaxed );
      m_generation.store( gen + 1, std::memory_order_release );
    }

  public:
    SpinLock_barrier( SpinLock_barrier const & )             = delete;
    SpinLock_barrier & operator=( SpinLock_barrier const & ) = delete;

    explicit SpinLock_barrier() : m_count( 0 ), m_generation( 0 ), m_count_reset_value( 0 ) {}

    //! Set the number of threads that must call count_down() to release the barrier.
    /*!
     * \param count Number of threads taking part in each round.
     */
    void setup( unsigned count )
    {
      m_count_reset_value = count;
      m_count.store( count, std::memory_order_relaxed );
    }

    //! Signal that one thread has arrived; the last one releases the barrier. Does not wait.
    void count_down()
    {
      if ( m_count.fetch_sub( 1, std::memory_order_acq_rel ) == 1 ) release();
    }

    //! Wait (spinning) until the current round of the barrier is released.
    void wait()
    {
      unsigned const gen{ m_generation.load( std::memory_order_acquire ) };
      while ( m_generation.load( std::memory_order_acquire ) == gen ) std::this_thread::yield();
    }

    //! Signal arrival and wait until all the threads of the round have arrived.
    void count_down_and_wait()
    {
      unsigned const gen{ m_generation.load( std::memory_order_acquire ) };
      if ( m_count.fetch_sub( 1, std::memory_order_acq_rel ) == 1 )
      {
        release();
        return;
      }
      while ( m_generation.load( std::memory_order_acquire ) == gen ) std::this_thread::yield();
    }
  };

  /*\
   |   ___               _
   |  | _ ) __ _ _ _ _ _(_)___ _ _
   |  | _ \/ _` | '_| '_| / -_) '_|
   |  |___/\__,_|_| |_| |_\___|_|
  \*/

  //! Barrier based on a mutex and a condition variable.
  class Barrier
  {
    int                     m_to_be_done;
    std::mutex              m_mtx;
    std::condition_variable m_cond;

  public:
    Barrier() : m_to_be_done( 0 ) {}

    //! Set the number of threads that must arrive before the barrier opens.
    /*!
     * \param nthreads Number of threads taking part in the barrier.
     */
    void setup( int nthreads ) { m_to_be_done = nthreads; }

    //! Signal that one thread has arrived; wake all waiters when the counter reaches zero. Does not wait.
    void count_down()
    {
      std::unique_lock<std::mutex> lck( m_mtx );
      if ( --m_to_be_done <= 0 ) m_cond.notify_all();
    }

    //! Block until the counter of the barrier has reached zero.
    void wait()
    {
      std::unique_lock<std::mutex> lck( m_mtx );
      m_cond.wait( lck, [&]() -> bool { return m_to_be_done <= 0; } );
    }

    //! Signal arrival and block until all the threads have arrived.
    void count_down_and_wait()
    {
      std::unique_lock<std::mutex> lck( m_mtx );
      if ( --m_to_be_done <= 0 ) { m_cond.notify_all(); }
      else
      {
        m_cond.wait( lck, [&]() -> bool { return m_to_be_done <= 0; } );
      }
    }
  };

  /*\
   |   ___ _            _     ___                      _
   |  / __(_)_ __  _ __| |___/ __| ___ _ __  __ _ _ __| |_  ___ _ _ ___
   |  \__ \ | '  \| '_ \ / -_)__ \/ -_) '  \/ _` | '_ \ ' \/ _ \ '_/ -_)
   |  |___/_|_|_|_| .__/_\___|___/\___|_|_|_\__,_| .__/_||_\___/_| \___|
   |              |_|                            |_|
  \*/

  //! Two-state (red/green) semaphore: threads wait until the semaphore has the color they need.
  class SimpleSemaphore
  {
  private:
    bool                        m_is_red;
    unsigned                    m_waiting_green;
    unsigned                    m_waiting_red;
    std::mutex                  m_mutex;
    std::condition_variable_any m_cv_red;
    std::condition_variable_any m_cv_green;

  public:
    SimpleSemaphore() noexcept : m_is_red( false ), m_waiting_green( 0 ), m_waiting_red( 0 ) {}

    //! Set the semaphore to green and wake the threads waiting for green.
    void green() noexcept
    {
      std::unique_lock<std::mutex> lock( m_mutex );
      m_is_red = false;
      if ( m_waiting_green > 1 )
        m_cv_green.notify_all();
      else if ( m_waiting_green > 0 )
        m_cv_green.notify_one();
    }

    //! Set the semaphore to red and wake the threads waiting for red.
    void red() noexcept
    {
      std::unique_lock<std::mutex> lock( m_mutex );
      m_is_red = true;
      if ( m_waiting_red > 1 )
        m_cv_red.notify_all();
      else if ( m_waiting_red > 0 )
        m_cv_red.notify_one();
    }

    //! Block while the semaphore is red; return when it is green.
    void wait() noexcept
    {
      std::unique_lock<std::mutex> lock( m_mutex );
      ++m_waiting_green;
      while ( m_is_red ) m_cv_green.wait( lock );
      --m_waiting_green;
    }

    //! Block while the semaphore is green; return when it is red.
    void wait_red() noexcept
    {
      std::unique_lock<std::mutex> lock( m_mutex );
      ++m_waiting_red;
      while ( !m_is_red ) m_cv_red.wait( lock );
      --m_waiting_red;
    }
  };

  /*\
   |  __        __         _             _
   |  \ \      / /__  _ __| | _____ _ __| |    ___   ___  _ __
   |   \ \ /\ / / _ \| '__| |/ / _ \ '__| |   / _ \ / _ \| '_ \
   |    \ V  V / (_) | |  |   <  __/ |  | |__| (_) | (_) | |_) |
   |     \_/\_/ \___/|_|  |_|\_\___|_|  |_____\___/ \___/| .__/
   |                                                     |_|
  \*/
  //! Worker thread that executes, one at a time, jobs submitted by the owner.
  /*!
   * The thread is started by the constructor and joined by the destructor.
   * A new job is accepted only when the previous one has completed.
   */
  class WorkerLoop
  {
    bool                  m_active;
    bool                  m_running;
    bool                  m_do_job;
    std::thread           m_running_thread;
    std::function<void()> m_job;

    std::mutex              m_mutex;
    std::condition_variable m_cv;

    void worker_loop()
    {
      for ( ;; )
      {
        std::unique_lock lk( m_mutex );
        m_cv.wait( lk, [this] { return this->m_do_job || !this->m_active; } );
        if ( !m_active ) break;
        m_running = true;
        m_job();
        m_do_job  = false;
        m_running = false;
        m_cv.notify_one();
      }
    }

  public:
    WorkerLoop( WorkerLoop && )                  = delete;
    WorkerLoop( WorkerLoop const & )             = delete;
    WorkerLoop & operator=( WorkerLoop const & ) = delete;
    WorkerLoop & operator=( WorkerLoop && )      = delete;

    WorkerLoop() : m_active( true ), m_running( false ), m_do_job( false ), m_job( []() -> void {} )
    { m_running_thread = std::thread( &WorkerLoop::worker_loop, this ); }

    ~WorkerLoop()
    {
      {
        std::lock_guard lk( m_mutex );
        m_active  = false;
        m_running = true;
        m_do_job  = true;
      }
      m_cv.notify_one();
      if ( m_running_thread.joinable() ) m_running_thread.join();
    }

    //! Submit a job to the worker thread (waits for the previous job to complete).
    /*!
     * \param fun Function executed by the worker thread; a copy is stored.
     */
    void exec( std::function<void()> & fun )
    {
      std::unique_lock lk( m_mutex );
      m_cv.wait( lk, [this] { return !this->m_do_job; } );
      m_cv.wait( lk, [this] { return !this->m_running; } );
      m_job    = fun;
      m_do_job = true;
      m_cv.notify_one();
    }

    //! Run again the last submitted job (waits for the previous job to complete).
    void exec()
    {
      std::unique_lock lk( m_mutex );
      m_cv.wait( lk, [this] { return !this->m_do_job; } );
      m_cv.wait( lk, [this] { return !this->m_running; } );
      m_do_job = true;
      m_cv.notify_one();
    }

    //! Block until the pending job has completed.
    void wait()
    {
      std::unique_lock lk( m_mutex );
      m_cv.wait( lk, [this] { return !this->m_do_job; } );
      m_cv.notify_one();
    }

    //! Bind a callable to its arguments and submit it with exec().
    /*!
     * \tparam Func Type of the callable.
     * \tparam Args Types of the arguments bound to the callable.
     * \param func Callable to execute on the worker thread.
     * \param args Arguments forwarded to the callable.
     */
    template <typename Func, typename... Args> void run( Func && func, Args &&... args )
    {
      std::function<void()> f = std::bind( func, std::forward<Args>( args )... );
      this->exec( f );
    }

    //! Id of the worker thread.
    //! \return The thread id.
    std::thread::id     get_id() const { return m_running_thread.get_id(); }
    //! Constant access to the worker thread object.
    //! \return Constant reference to the thread.
    std::thread const & get_thread() const { return m_running_thread; }
    //! Access to the worker thread object.
    //! \return Reference to the thread.
    std::thread &       get_thread() { return m_running_thread; }
  };

  /*\
   |  __      __    _ _ __      __       _
   |  \ \    / /_ _(_) |\ \    / /__ _ _| |_____ _ _
   |   \ \/\/ / _` | |  _\ \/\/ / _ \ '_| / / -_) '_|
   |    \_/\_/\__,_|_|\__|\_/\_/\___/_| |_\_\___|_|
  \*/

  //! Counter of active workers; wait() busy-waits until all of them have left.
  class WaitWorker
  {
  private:
    std::atomic<int> n_worker = 0;

  public:
    WaitWorker() = default;

    //! Busy-wait until the number of workers inside is zero.
    void wait()
    {
      while ( n_worker.load( std::memory_order_relaxed ) != 0 ) {}
    }

    //! Register one more active worker.
    void enter() { ++n_worker; }
    //! Unregister one active worker.
    void leave() { --n_worker; }
  };

  /*\
   |   ___ _                    ___                  _
   |  | _ |_)_ _  __ _ _ _ _  _/ __| ___ __ _ _ _ __| |_
   |  | _ \ | ' \/ _` | '_| || \__ \/ -_) _` | '_/ _| ' \
   |  |___/_|_||_\__,_|_|  \_, |___/\___\__,_|_| \__|_||_|
   |                       |__/
  \*/

  //! Associative map `std::thread::id` -> `DATA *`, safe for concurrent use.
  /*!
   * The entries are kept sorted by thread id so that a lookup is a binary
   * search.  Only the POINTERS are stored in the vector, so a `DATA` object
   * never moves and the pointer returned by `search` stays valid even when
   * another thread later grows the table.
   *
   * Concurrency is handled by a `std::shared_mutex`: readers share the lock,
   * the (rare) insertion takes it exclusively and repeats the search, since
   * another thread may have inserted the very same id in the meanwhile.
   */
  template <typename DATA> class BinarySearch
  {
  private:
    using DATA_TYPE = std::pair<std::thread::id, DATA *>;
    mutable std::vector<DATA_TYPE> m_data;
    mutable std::shared_mutex      m_mutex;

    //! Index of the first entry whose id is not less than `id`.
    /*!
     * The caller must hold the lock.  The returned index is in
     * `[0,m_data.size()]`, so it must be compared with `size()` BEFORE
     * being used to access the vector.
     */
    size_t lower_bound( std::thread::id const & id ) const
    {
      size_t lo{ 0 };
      size_t hi{ m_data.size() };
      while ( lo < hi )
      {
        size_t const mid{ lo + ( ( hi - lo ) >> 1 ) };
        if ( m_data[mid].first < id )
          lo = mid + 1;
        else
          hi = mid;
      }
      return lo;
    }

  public:
    BinarySearch( BinarySearch const & )             = delete;
    BinarySearch & operator=( BinarySearch const & ) = delete;

    BinarySearch() { m_data.reserve( 64 ); }

    ~BinarySearch()
    {
      std::unique_lock<std::shared_mutex> lock( m_mutex );
      for ( auto const & a : m_data ) delete a.second;
      m_data.clear();
    }

    //! Delete all the stored `DATA` objects and empty the table.
    void clear()
    {
      std::unique_lock<std::shared_mutex> lock( m_mutex );
      for ( auto const & a : m_data ) delete a.second;
      m_data.clear();
      m_data.reserve( 64 );
    }

    //! Return the `DATA` associated with `id`, creating it when missing.
    /*!
     * \param id  thread id used as a key
     * \param ok  set to true when the entry already existed, false when a
     *            new one has just been created
     * \return Pointer to the `DATA` object associated with `id`.
     */
    DATA * search( std::thread::id const & id, bool & ok ) const
    {
      {
        std::shared_lock<std::shared_mutex> lock( m_mutex );
        size_t const                        pos{ lower_bound( id ) };
        if ( pos < m_data.size() && m_data[pos].first == id )
        {
          ok = true;
          return m_data[pos].second;
        }
      }

      // not found: take the lock exclusively and search again, the table may
      // have changed between the two locks
      std::unique_lock<std::shared_mutex> lock( m_mutex );
      size_t const                        pos{ lower_bound( id ) };
      if ( pos < m_data.size() && m_data[pos].first == id )
      {
        ok = true;
        return m_data[pos].second;
      }

      ok = false;
      DATA * res{ new DATA() };
      m_data.emplace( m_data.begin() + static_cast<std::ptrdiff_t>( pos ), id, res );
      return res;
    }
  };

  /*\
   |         _                                             _ _
   |    __ _| |_     ___  ___ ___  _ __   ___     _____  _(_) |_
   |   / _` | __|   / __|/ __/ _ \| '_ \ / _ \   / _ \ \/ / | __|
   |  | (_| | |_    \__ \ (_| (_) | |_) |  __/  |  __/>  <| | |_
   |   \__,_|\__|___|___/\___\___/| .__/ \___|___\___/_/\_\_|\__|
   |           |_____|            |_|       |_____|
  \*/

  //! RAII guard that calls a function when it goes out of scope (see at_scope_exit()).
  /*!
   * \tparam Destructor Type of the callable executed at destruction.
   */
  template <class Destructor> class at_scope_exit_impl
  {
    Destructor m_destructor;
    bool       m_active;

  public:
    at_scope_exit_impl( at_scope_exit_impl const & )             = delete;
    at_scope_exit_impl & operator=( at_scope_exit_impl const & ) = delete;

    //! Default constructor: creates an inactive guard that does nothing at destruction.
    at_scope_exit_impl() : m_active( false ) {}

    //! Construct an active guard that will call `destructor` (moved) at destruction.
    /*!
     * \param destructor Callable executed when the guard is destroyed.
     */
    explicit at_scope_exit_impl( Destructor && destructor )
      : m_destructor( std::forward<Destructor>( destructor ) ), m_active( true )
    {
    }

    //! Construct an active guard that will call `destructor` (copied) at destruction.
    /*!
     * \param destructor Callable executed when the guard is destroyed.
     */
    explicit at_scope_exit_impl( Destructor const & destructor ) : m_destructor( destructor ), m_active( true ) {}

    //! Move constructor; the moved-from guard becomes inactive.
    /*!
     * \param x Guard to move from.
     */
    at_scope_exit_impl( at_scope_exit_impl && x ) noexcept
      : m_destructor( std::move( x.m_destructor ) ), m_active( x.m_active )
    { x.m_active = false; }

    //! Move assignment; the moved-from guard becomes inactive.
    /*!
     * \param x Guard to move from.
     * \return Reference to this guard.
     */
    at_scope_exit_impl & operator=( at_scope_exit_impl && x )
    {
      m_destructor = std::move( x.m_destructor );
      m_active     = x.m_active;
      x.m_active   = false;
      return *this;
    }

    ~at_scope_exit_impl()
    {
      if ( m_active ) m_destructor();
    }
  };

  //! Create a guard that calls `fun` at the end of the enclosing scope.
  /*!
   * \tparam Function Type of the callable.
   * \param fun Callable executed when the returned guard is destroyed.
   * \return The guard; it must be kept alive until the end of the scope.
   */
  template <class Function> auto at_scope_exit( Function && fun ) -> at_scope_exit_impl<Function>
  { return at_scope_exit_impl<Function>( std::forward<Function>( fun ) ); }

  //! Create a guard that calls `fun` at the end of the enclosing scope (the callable is kept by reference).
  /*!
   * \tparam Function Type of the callable.
   * \param fun Callable executed when the returned guard is destroyed; it must outlive the guard.
   * \return The guard; it must be kept alive until the end of the scope.
   */
  template <class Function> auto at_scope_exit( Function const & fun ) -> at_scope_exit_impl<Function const &>
  { return at_scope_exit_impl<Function const &>( fun ); }

  /*! @} */

}  // namespace Utils

//
// eof: ThreadUtils.hxx
//

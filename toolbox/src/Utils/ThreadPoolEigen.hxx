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
// file: ThreadPoolEigen.hxx
//

#pragma once

#ifdef __clang__
#pragma clang diagnostic ignored "-Wunused-parameter"
#endif

#if defined(__GNUC__) && !defined(__clang__)
#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Wpragmas"
#pragma GCC diagnostic ignored "-Wduplicated-branches"
#pragma GCC diagnostic ignored "-Winterference-size"
#pragma GCC diagnostic ignored "-Wunused-parameter"
#pragma GCC diagnostic ignored "-Wmaybe-uninitialized"
#endif

#include "3rd/Eigen/ThreadPool"

#if defined(__GNUC__) && !defined(__clang__)
#pragma GCC diagnostic pop
#endif

namespace Utils
{

  //! Thread pool based on `Eigen::ThreadPool`.
  /*!
   * The number of pending jobs is counted with an atomic counter; wait() spins
   * (yielding the CPU) until it reaches zero.  Exceptions thrown by a job are
   * caught and ignored.
   */
  class ThreadPoolEigen : public ThreadPoolBase
  {
  public:
    //! Type of the jobs accepted by the pool.
    using FUN = ThreadPoolBase::FUN;

  private:
    Eigen::ThreadPool   m_pool;
    std::atomic<size_t> m_pending;
    unsigned            m_nthread;

  public:
    //! Construct the pool.
    /*!
     * \param nthread Number of worker threads (at least one is always created).
     */
    explicit ThreadPoolEigen( unsigned nthread )
      : m_pool( int( check_nthread( nthread ) ) ), m_pending( 0 ), m_nthread( check_nthread( nthread ) )
    {
    }

    virtual ~ThreadPoolEigen() override { wait(); }

    //! Name of the thread pool (static version).
    /*!
     * \return A string describing the type of thread pool.
     */
    static char const * Name() { return "ThreadPoolEigen"; }

    //! Name of the thread pool.
    /*!
     * \return A string describing the type of thread pool.
     */
    char const * name() const override { return Name(); }

    //! Number of worker threads of the pool.
    /*!
     * \return Number of workers.
     */
    unsigned thread_count() const override { return m_nthread; }

    //! Submit a job to the pool.
    /*!
     * \param fun Function to be executed by a worker thread.
     */
    void exec( FUN && fun ) override
    {
      m_pending.fetch_add( 1, std::memory_order_relaxed );

      m_pool.Schedule(
        [this, f = std::move( fun )]() mutable
        {
          try
          {
            f();
          }
          catch ( ... )
          {
            // opzionale: logging
          }
          m_pending.fetch_sub( 1, std::memory_order_release );
        } );
    }

    //! Wait (spinning) until all the submitted jobs have been completed.
    void wait() override
    {
      while ( m_pending.load( std::memory_order_acquire ) != 0 ) { std::this_thread::yield(); }
    }
  };

}  // namespace Utils

//
// eof: ThreadPoolEigen.hxx
//

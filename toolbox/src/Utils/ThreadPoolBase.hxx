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
// file: ThreadPoolBase.hxx
//

namespace Utils
{

  /*!
   * \addtogroup THREAD
   * @{
   */

  /*\
   |   _____ _                    _ ___          _ ___
   |  |_   _| |_  _ _ ___ __ _ __| | _ \___  ___| | _ ) __ _ ___ ___
   |    | | | ' \| '_/ -_) _` / _` |  _/ _ \/ _ \ | _ \/ _` (_-</ -_)
   |    |_| |_||_|_| \___\__,_\__,_|_| \___/\___/_|___/\__,_/__/\___|
  \*/

  //! Abstract base class of the thread pools.
  /*!
   * Defines the common interface: submit a job with exec() or run(), wait for
   * the completion of the submitted jobs with wait().  Copy and move are disabled.
   */
  class ThreadPoolBase
  {
  protected:
    //! Abstract interface of a task that can be executed by a pool.
    class Task
    {
    public:
      virtual ~Task()        = default;
      //! Execute the task.
      virtual void execute() = 0;
    };
    //! Concrete task wrapping a callable object.
    /*!
     * \tparam Callable Type of the stored callable (invoked with no arguments).
     */
    template <typename Callable> class ConcreteTask : public Task
    {
      Callable callable;

    public:
      //! Construct the task by moving the callable.
      /*!
       * \param c Callable stored in the task.
       */
      explicit ConcreteTask( Callable && c ) : callable( std::move( c ) ) {}
      //! Invoke the stored callable.
      void execute() override { callable(); }
    };

    //! Type of the jobs accepted by the pool: a function without arguments and without return value.
    typedef std::function<void( void )> FUN;
    // typedef std::unique_ptr<FUN>      PFUN;

    //! Force the number of threads to be at least one.
    /*!
     * A pool built with `nthread == 0` has no worker at all: depending on the
     * implementation `exec()` would index an empty vector or enqueue a task
     * that nobody will ever consume, making `wait()` hang forever.
     *
     * \param nthread Requested number of threads.
     * \return `nthread`, or 1 if `nthread` is zero.
     */
    static constexpr unsigned check_nthread( unsigned nthread ) { return nthread > 0 ? nthread : 1; }

  public:
    // disable copy
    ThreadPoolBase( ThreadPoolBase const & )             = delete;
    ThreadPoolBase( ThreadPoolBase && )                  = delete;
    ThreadPoolBase & operator=( ThreadPoolBase const & ) = delete;
    ThreadPoolBase & operator=( ThreadPoolBase && )      = delete;

    ThreadPoolBase() = default;

    virtual ~ThreadPoolBase() = default;

    // virtual void exec( std::function<void()> && ) = 0;
    //! Submit a job to the pool.
    /*!
     * The unnamed argument is the job (a function object with signature `void()`)
     * that is queued for execution by one of the worker threads.
     */
    virtual void exec( FUN && ) = 0;

    //! Bind a callable to its arguments and submit it with exec().
    /*!
     * \tparam Func Type of the callable.
     * \tparam Args Types of the arguments bound to the callable.
     * \param func Callable to execute.
     * \param args Arguments forwarded (bound) to the callable.
     */
    template <typename Func, typename... Args> void run( Func && func, Args &&... args )
    { this->exec( std::bind( std::forward<Func>( func ), std::forward<Args>( args )... ) ); }

    //! Wait until all the submitted jobs have been completed.
    virtual void         wait()               = 0;
    //! Number of worker threads of the pool.
    /*!
     * \return Number of workers.
     */
    virtual unsigned     thread_count() const = 0;
    //! Name of the thread pool implementation.
    /*!
     * \return A string describing the type of thread pool.
     */
    virtual char const * name() const         = 0;
  };

  namespace tp
  {

    /*\
     |    ___
     |   / _ \ _   _  ___ _   _  ___
     |  | | | | | | |/ _ \ | | |/ _ \
     |  | |_| | |_| |  __/ |_| |  __/
     |   \__\_\\__,_|\___|\__,_|\___|
    \*/

    //! Fixed-capacity FIFO queue (circular buffer) of tasks, protected by a mutex.
    class Queue
    {
    public:
      //! Task stored in the queue; it deletes itself after being executed.
      class TaskData
      {
        std::function<void()> m_fun;

      public:
        //! Construct the task by moving the function.
        /*!
         * \param f Function to be executed.
         */
        TaskData( std::function<void()> && f ) : m_fun( std::move( f ) ) {}
        //! Construct the task by copying the function.
        /*!
         * \param f Function to be executed.
         */
        TaskData( std::function<void()> & f ) : m_fun( f ) {}
        //! Execute the function and then delete this object (`delete this`).
        void operator()()
        {
          m_fun();
          delete this;
        }
        ~TaskData() = default;
      };

    private:
      mutable std::mutex      m_mutex;
      std::vector<TaskData *> m_queue_data;

      unsigned m_size, m_capacity;
      unsigned m_push_ptr = 0;
      unsigned m_pop_ptr  = 0;

      TaskData * pop_nolock()
      {
        unsigned ipos{ m_pop_ptr };
        if ( ++m_pop_ptr == m_size ) m_pop_ptr = 0;
        return m_queue_data[ipos];
      }

      void clear_nolock()
      {
        while ( m_push_ptr != m_pop_ptr ) delete pop_nolock();
        m_push_ptr = 0;
        m_pop_ptr  = 0;
      }

    public:
      Queue( Queue const & )             = delete;
      Queue( Queue && )                  = delete;
      Queue & operator=( Queue const & ) = delete;
      Queue & operator=( Queue && )      = delete;

      //! Construct a queue able to hold `capacity` tasks.
      /*!
       * \param capacity Maximum number of tasks.
       */
      explicit Queue( unsigned capacity )
        : m_queue_data( size_t( capacity + 1 ) ), m_size( capacity + 1 ), m_capacity( capacity )
      {
      }

      //! Append a task to the queue (no check is done on the capacity).
      /*!
       * \param task Task to be queued; it is deleted by the queue on clear()/resize(), or by itself after execution.
       */
      void push( TaskData * task )
      {
        std::lock_guard<std::mutex> lock( m_mutex );
        m_queue_data[m_push_ptr] = task;
        if ( ++m_push_ptr == m_size ) m_push_ptr = 0;
      }

      //! Remove and return the oldest task (no check is done that the queue is not empty).
      /*!
       * \return Pointer to the removed task.
       */
      TaskData * pop()
      {
        std::lock_guard<std::mutex> lock( m_mutex );
        return pop_nolock();
      }

      //! Number of tasks currently in the queue.
      /*!
       * \return Number of tasks.
       */
      unsigned size() const
      {
        std::lock_guard<std::mutex> lock( m_mutex );
        return ( ( m_push_ptr + m_size ) - m_pop_ptr ) % m_size;
      }

      //! Check if the queue is empty.
      /*!
       * \return `true` if the queue holds no task.
       */
      bool empty() const
      {
        std::lock_guard<std::mutex> lock( m_mutex );
        return m_push_ptr == m_pop_ptr;
      }

      //! Check if the queue holds as many tasks as its capacity.
      /*!
       * \return `true` if the queue is full.
       */
      bool is_full() const
      {
        std::lock_guard<std::mutex> lock( m_mutex );
        unsigned                    sz = ( ( m_push_ptr + m_size ) - m_pop_ptr ) % m_size;
        return sz >= m_capacity;
      }

      //! Maximum number of tasks the queue can hold.
      /*!
       * \return Capacity of the queue.
       */
      unsigned capacity() const { return m_capacity; }

      //! clear queue and delete tasks
      void clear()
      {
        std::lock_guard<std::mutex> lock( m_mutex );
        clear_nolock();
      }

      //! Delete the queued tasks and change the capacity of the queue.
      /*!
       * \param capacity New maximum number of tasks.
       */
      void resize( unsigned capacity )
      {
        std::lock_guard<std::mutex> lock( m_mutex );
        clear_nolock();
        m_size     = capacity + 1;
        m_capacity = capacity;
        m_queue_data.resize( m_size );
      }

      ~Queue() = default;
    };
  }  // namespace tp

  /*! @} */

}  // namespace Utils

//
// eof: ThreadPoolBase.hxx
//

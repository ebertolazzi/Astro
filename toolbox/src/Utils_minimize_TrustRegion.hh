/*--------------------------------------------------------------------------*\
 |                                                                          |
 |  Copyright (C) 2025                                                      |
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
// file: Utils_minimize_TrustRegion.hh
//

#pragma once

#ifndef UTILS_MINIMIZE_TRUST_REGION_dot_HH
#define UTILS_MINIMIZE_TRUST_REGION_dot_HH

#include "Utils_fmt.hh"
#include "Utils_minimize_BBOX_Common.hh"
#include "Utils_ssolver.hh"

namespace Utils
{

  // ===========================================================================
  // Trust Region Subproblem Solver
  // ===========================================================================

  //! Solver for the trust-region subproblem \f$ \min \tfrac12 p^T H p + g^T p \f$ subject to \f$ \|p\| \le \Delta \f$.
  //! The algorithm is selected through Options::method (dogleg, Steihaug CG, More-Sorensen, regularized).
  //! \tparam Scalar Floating point type of the problem data.
  template <typename Scalar = double> class TrustRegionSolver
  {
  public:
    //! Dense column vector type.
    using Vector       = Eigen::Matrix<Scalar, Eigen::Dynamic, 1>;
    //! Integer (index) type.
    using integer      = Eigen::Index;
    //! Sparse matrix type used for the Hessian.
    using SparseMatrix = Eigen::SparseMatrix<Scalar>;
    //! Dense matrix type.
    using DenseMatrix  = Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic>;

    //! Algorithm used to solve the trust-region subproblem.
    enum class Method
    {
      //! Powell's dogleg method.
      DOGLEG,         // Powell's dogleg method
      //! Steihaug's truncated conjugate gradient.
      STEIHAUG_CG,    // Steihaug's conjugate gradient
      //! More-Sorensen method with (nearly) exact solution.
      MORE_SORENSEN,  // More-Sorensen with exact solution
      //! Simple regularization (fallback).
      REGULARIZED     // Simple regularization (fallback)
    };

    //! Options of the trust-region subproblem solver.
    struct Options
    {
      //! Algorithm used by TrustRegionSolver::solve.
      Method  method           = Method::MORE_SORENSEN;
      //! Relative tolerance for the termination of the CG iterations.
      Scalar  cg_tol           = 0.1;  // Tolerance for CG termination
      //! Maximum number of CG iterations.
      integer cg_max_iter      = 20;   // Max CG iterations
      //! General tolerance (zero gradient, degenerate directions, boundary test).
      Scalar  tol              = 1e-9;
      //! Tolerance of the Newton iteration of the More-Sorensen method.
      Scalar  ms_tol           = 1e-8;  // Tolerance for More-Sorensen Newton
      //! Maximum number of Newton iterations of the More-Sorensen method.
      integer ms_max_iter      = 10;    // Max Newton iterations for More-Sorensen
      //! If true use preconditioning in the CG iterations.
      bool    use_precondition = true;  // Use preconditioning in CG
      //! Minimum ratio \f$ \|p\|/\Delta \f$ for the dogleg method (not used by the current implementation).
      Scalar  min_radius_ratio = 0.1;   // Minimum p_norm/Δ for dogleg
      //! Maximum ratio \f$ \|p\|/\Delta \f$ for the dogleg method (not used by the current implementation).
      Scalar  max_radius_ratio = 0.8;   // Maximum p_norm/Δ for dogleg
    };

  private:
    Options m_opts;

    /**
     * @brief Compute Cauchy point (steepest descent within trust region)
     *
     * Solves: min α s.t. ‖αg‖ ≤ Δ
     * Solution: α = min(Δ/‖g‖, gᵀg/gᵀHg)
     */
    Vector compute_cauchy_point( Vector const & g, SparseMatrix const & H, Scalar delta ) const
    {
      Scalar g_norm = g.norm();
      if ( g_norm < std::numeric_limits<Scalar>::epsilon() ) return Vector::Zero( g.size() );

      // Maximum step to trust region boundary
      Scalar alpha_max = delta / g_norm;

      // Optimal step for quadratic model along gradient
      Scalar gHg = g.dot( H * g );
      Scalar alpha_opt;

      if ( gHg > 0 ) { alpha_opt = ( g.dot( g ) / gHg ); }
      else
      {
        // Negative curvature: take maximum step
        alpha_opt = alpha_max;
      }

      // Take minimum
      Scalar alpha = std::min( alpha_max, alpha_opt );
      return -alpha * g;
    }

    /**
     * @brief Dogleg method (Powell 1970)
     *
     * Path: p(τ) = { τ·p_u,           0 ≤ τ ≤ 1
     *               p_u + (τ-1)(p_b - p_u), 1 ≤ τ ≤ 2 }
     * where p_u = - (gᵀg/gᵀHg)·g (Cauchy point)
     *       p_b = -H⁻¹g (Newton point)
     *
     * The second leg is parametrised here by t = τ-1 in [0,1].
     * The method requires H positive definite: when it is not, the Newton
     * point is discarded and the Cauchy point is used.
     */
    bool solve_dogleg( Vector const & g, SparseMatrix const & H, Scalar delta, Vector & p ) const
    {
      try
      {
        // Handle zero gradient
        if ( g.norm() < m_opts.tol )
        {
          p.setZero( g.size() );
          return true;
        }

        // Compute Cauchy point: it is always a valid step, it is the fallback
        // of every branch below
        Vector p_u      = compute_cauchy_point( g, H, delta );
        Scalar p_u_norm = p_u.norm();

        // Compute Newton point
        SymmetricSolver<Scalar> solver( H, 0 );
        Vector                  p_b = solver.solve( -g );

        // The dogleg path is meaningful only when H is positive definite along
        // p_b: with an indefinite H the solution of H p = -g is a saddle point
        // of the model and must NOT be used.  Reject it with a cheap check.
        bool const p_b_usable{ p_b.allFinite() && g.dot( p_b ) < 0 && p_b.dot( H * p_b ) > 0 };

        if ( !p_b_usable )
        {
          p = p_u;
          if ( p_u_norm > delta ) p *= delta / p_u_norm;
          return true;
        }

        Scalar p_b_norm = p_b.norm();

        // If Newton point inside trust region, accept it
        if ( p_b_norm <= delta )
        {
          p = p_b;
          return true;
        }

        // If Cauchy point on (or outside) the boundary, return it clipped
        if ( p_u_norm >= delta * ( 1 - m_opts.tol ) )
        {
          p = p_u * ( delta / p_u_norm );
          return true;
        }

        // Second leg of the path: p(t) = p_u + t (p_b - p_u), t in [0,1].
        //
        // NOTE: the quadratic below is written in the parameter `t` of the
        // segment, NOT in the parameter τ in [1,2] of the classical
        // description p(τ) = p_u + (τ-1)(p_b - p_u).  Solving for `t` and then
        // using the result as `τ` puts the step outside the trust region and
        // can make the model INCREASE instead of decreasing.
        Vector d = p_b - p_u;
        Scalar a = d.dot( d );
        Scalar b = 2 * p_u.dot( d );
        Scalar c = p_u.dot( p_u ) - delta * delta;  // <= 0 here

        if ( !( a > 0 ) )
        {
          // p_b == p_u, nothing to interpolate
          p = p_u * ( delta / p_u_norm );
          return true;
        }

        Scalar disc = b * b - 4 * a * c;
        if ( disc < 0 )
        {
          // cannot happen with c <= 0, keep it as a numerical guard
          p = p_u * ( delta / p_u_norm );
          return true;
        }

        // Since c <= 0 the two roots have opposite signs and the wanted one is
        // the nonnegative one.  Use the numerically stable form of the
        // quadratic formula to avoid cancellation.
        Scalar const sqrt_disc{ std::sqrt( disc ) };
        Scalar const q{ b >= 0 ? -( b + sqrt_disc ) / 2 : ( sqrt_disc - b ) / 2 };
        Scalar       t{ b >= 0 ? ( q != 0 ? c / q : Scalar( 0 ) ) : q / a };

        t = std::min( Scalar( 1 ), std::max( Scalar( 0 ), t ) );

        p = p_u + t * d;
        return true;
      }
      catch ( ... )
      {
        // Fallback to steepest descent
        p             = compute_cauchy_point( g, H, delta );
        Scalar p_norm = p.norm();
        if ( p_norm > delta ) p *= delta / p_norm;
        return true;
      }
    }

    /**
     * @brief Steihaug's conjugate gradient method
     *
     * Solves trust-region subproblem approximately using CG.
     * Terminates when:
     * 1. ‖p‖ ≥ Δ (hit boundary)
     * 2. Negative curvature detected
     * 3. Residual small enough
     */
    bool solve_steihaug_cg( Vector const & g, SparseMatrix const & H, Scalar delta, Vector & p ) const
    {
      p.setZero( g.size() );

      // Handle zero gradient case
      Scalar g_norm = g.norm();
      if ( g_norm < m_opts.tol )
      {
        return true;  // p = 0 is optimal
      }

      Vector r = -g;  // Initial residual: r = -g - H·p (p=0)
      Vector d = r;   // Initial search direction

      Scalar rTr = r.dot( r );
      Scalar rTr_old;
      Scalar alpha, beta;

      for ( integer k = 0; k < m_opts.cg_max_iter; ++k )
      {
        // Compute Hd
        Vector Hd = H * d;

        // Check for negative curvature
        Scalar dHd = d.dot( Hd );
        if ( dHd <= 0 )
        {
          // Negative curvature: move to boundary along d
          Scalar p_norm  = p.norm();
          Scalar p_dot_d = p.dot( d );
          Scalar d_norm2 = d.dot( d );

          if ( d_norm2 < m_opts.tol ) break;  // Avoid division by zero

          Scalar a = d_norm2;
          Scalar b = 2.0 * p_dot_d;
          Scalar c = p_norm * p_norm - delta * delta;

          Scalar disc = b * b - 4.0 * a * c;
          if ( disc < 0 ) break;

          Scalar sqrt_disc = std::sqrt( disc );
          Scalar tau1      = ( -b + sqrt_disc ) / ( 2.0 * a );
          Scalar tau2      = ( -b - sqrt_disc ) / ( 2.0 * a );

          Scalar tau = std::max( tau1, tau2 );
          if ( tau > 0 && tau < 1e6 )
          {  // Reasonable tau
            p += tau * d;
            return true;
          }
          break;
        }

        // Standard CG step
        alpha = rTr / dHd;

        // Check if step would exceed trust region
        Vector p_new      = p + alpha * d;
        Scalar p_new_norm = p_new.norm();

        if ( p_new_norm >= delta )
        {
          // Move to boundary
          Scalar p_norm  = p.norm();
          Scalar p_dot_d = p.dot( d );
          Scalar d_norm2 = d.dot( d );

          if ( d_norm2 < m_opts.tol ) break;

          Scalar a = d_norm2;
          Scalar b = 2.0 * p_dot_d;
          Scalar c = p_norm * p_norm - delta * delta;

          Scalar disc = b * b - 4.0 * a * c;
          if ( disc < 0 ) break;

          Scalar sqrt_disc = std::sqrt( disc );
          Scalar tau1      = ( -b + sqrt_disc ) / ( 2.0 * a );
          Scalar tau2      = ( -b - sqrt_disc ) / ( 2.0 * a );

          Scalar tau = std::max( tau1, tau2 );
          if ( tau > 0 && tau < 1e6 )
          {
            p += tau * d;
            return true;
          }
          break;
        }

        // Accept step
        p = p_new;
        r -= alpha * Hd;

        // Check convergence
        rTr_old = rTr;
        rTr     = r.dot( r );

        if ( std::sqrt( rTr ) < m_opts.cg_tol * g_norm ) return true;

        // Update search direction
        beta = rTr / rTr_old;
        d    = r + beta * d;
      }

      // If we get here, scale to trust region boundary if necessary
      Scalar p_norm = p.norm();
      if ( p_norm > delta ) { p *= delta / p_norm; }
      return p_norm > 0;
    }

    /**
     * @brief More-Sorensen method for the EXACT trust-region solution
     *
     * The global minimiser of  min ½pᵀHp + gᵀp  s.t. ‖p‖ ≤ Δ  is characterised
     * by the optimality conditions
     *
     *   (H + λI) p = -g,   λ ≥ 0,   H + λI ⪰ 0,   λ (Δ - ‖p‖) = 0
     *
     * The semidefiniteness of H + λI is an essential part of the conditions:
     * accepting p = -H⁻¹g only because ‖p‖ ≤ Δ returns a saddle point (or a
     * maximiser) as soon as H is indefinite.
     *
     * Implementation:
     *
     * 1. fast path: a Cholesky factorization of H.  When it succeeds H is
     *    positive definite and, if ‖-H⁻¹g‖ ≤ Δ, that IS the solution;
     * 2. otherwise the spectral decomposition H = QΛQᵀ is used.  With ĝ = Qᵀg
     *    the step is p(λ) = -Q(Λ+λI)⁻¹ĝ and ‖p(λ)‖ decreases on (-λ₁,∞), so
     *    the secular equation ‖p(λ)‖ = Δ is solved by a safeguarded Newton
     *    iteration on φ(λ) = 1/‖p(λ)‖ - 1/Δ, which is almost linear.  Each
     *    iteration costs O(n) scalar operations, no refactorization;
     * 3. the "hard case" (ĝ orthogonal to the eigenspace of λ₁ and ‖p(-λ₁)‖ ≤ Δ,
     *    which includes g = 0 with λ₁ < 0) is handled explicitly by adding a
     *    multiple of the eigenvector of λ₁.
     */
    bool solve_more_sorensen( Vector const & g, SparseMatrix const & H, Scalar delta, Vector & p, Scalar & lambda )
      const
    {
      integer const n{ g.size() };

      // ---- fast path: H positive definite and Newton point inside ---------
      // the Cholesky factorization is also the cheap certificate that H is
      // positive definite
      try
      {
        SparseMatrix Hc{ H };
        Hc.makeCompressed();
        Eigen::SimplicialLLT<SparseMatrix> llt( Hc );
        if ( llt.info() == Eigen::Success )
        {
          Vector p0{ llt.solve( -g ) };
          if ( llt.info() == Eigen::Success && p0.allFinite() && p0.norm() <= delta * ( 1 + m_opts.tol ) )
          {
            p      = p0;
            lambda = 0;
            return true;
          }
        }
      }
      catch ( ... )
      {
        // fall through to the general case
      }

      // ---- general case: spectral decomposition ---------------------------
      DenseMatrix                                H_dense{ DenseMatrix( H ) };
      Eigen::SelfAdjointEigenSolver<DenseMatrix> eig( H_dense );

      if ( eig.info() != Eigen::Success )
      {
        // the spectrum is unavailable: Steihaug-CG is always a safe answer
        lambda = 0;
        return solve_steihaug_cg( g, H, delta, p );
      }

      Vector const &      eval{ eig.eigenvalues() };  // ascending order
      DenseMatrix const & evec{ eig.eigenvectors() };

      Vector const gh{ evec.transpose() * g };  // ĝ = Qᵀ g
      Scalar const lmin{ eval( 0 ) };

      Scalar const scale{ std::max( Scalar( 1 ), eval.cwiseAbs().maxCoeff() ) };
      Scalar const tiny{ 100 * std::numeric_limits<Scalar>::epsilon() * scale };

      // ‖p(λ)‖², skipping the (numerically) singular directions
      auto norm_of = [&]( Scalar s ) -> Scalar {
        Scalar acc{ 0 };
        for ( integer i{ 0 }; i < n; ++i )
        {
          Scalar const den{ eval( i ) + s };
          if ( std::abs( den ) > tiny )
          {
            Scalar const t{ gh( i ) / den };
            acc += t * t;
          }
        }
        return std::sqrt( acc );
      };

      auto p_of = [&]( Scalar s ) -> Vector {
        Vector y( n );
        for ( integer i{ 0 }; i < n; ++i )
        {
          Scalar const den{ eval( i ) + s };
          y( i ) = std::abs( den ) > tiny ? -gh( i ) / den : Scalar( 0 );
        }
        return evec * y;
      };

      Scalar const lo{ std::max( Scalar( 0 ), -lmin ) };  // λ cannot be smaller

      // ---- hard case ------------------------------------------------------
      // at λ = lo the matrix H+λI is singular: if the step is still inside the
      // region the solution lies on the boundary, along an eigenvector of λ₁
      if ( norm_of( lo ) <= delta )
      {
        Vector       p_hard{ p_of( lo ) };
        Scalar const rest{ delta * delta - p_hard.squaredNorm() };
        if ( rest > 0 )
        {
          // p_hard has no component on the eigenspace of λ₁ by construction
          Vector const v{ evec.col( 0 ) };
          Scalar const tau{ std::sqrt( rest ) };
          p_hard += ( g.dot( v ) > 0 ? -tau : tau ) * v;  // sign that decreases gᵀp
        }
        p      = p_hard;
        lambda = lo;
        return true;
      }

      // ---- boundary solution: solve ‖p(λ)‖ = Δ for λ > lo ------------------
      // φ(λ) = 1/‖p(λ)‖ - 1/Δ is increasing and almost linear in λ
      Scalar left{ lo };                         // here ‖p‖ > Δ
      Scalar right{ lo + gh.norm() / delta };    // here ‖p‖ <= Δ
      while ( norm_of( right ) > delta && right < Scalar( 1e300 ) ) right *= 2;

      lambda = right;
      for ( integer iter{ 0 }; iter < 100; ++iter )
      {
        Scalar const pn{ norm_of( lambda ) };

        if ( std::abs( pn - delta ) <= m_opts.ms_tol * delta ) break;

        if ( pn > delta )
          left = lambda;
        else
          right = lambda;

        // Newton step: φ'(λ) = ( Σ ĝᵢ²/(λᵢ+λ)³ ) / ‖p‖³
        Scalar dacc{ 0 };
        for ( integer i{ 0 }; i < n; ++i )
        {
          Scalar const den{ eval( i ) + lambda };
          if ( std::abs( den ) > tiny ) dacc += ( gh( i ) * gh( i ) ) / ( den * den * den );
        }

        Scalar lambda_new{ lambda };
        if ( pn > 0 && dacc > 0 )
        {
          Scalar const phi{ 1 / pn - 1 / delta };
          Scalar const dphi{ dacc / ( pn * pn * pn ) };
          lambda_new = lambda - phi / dphi;
        }

        // safeguard: the iterate must stay strictly inside the bracket
        if ( !( lambda_new > left && lambda_new < right ) ) lambda_new = ( left + right ) / 2;

        bool const converged{ std::abs( lambda_new - lambda ) <= m_opts.ms_tol * ( 1 + std::abs( lambda ) ) };
        lambda = lambda_new;
        if ( converged ) break;
      }

      p = p_of( lambda );

      // last safety net: never return a step outside the trust region
      Scalar const pn{ p.norm() };
      if ( pn > delta ) p *= delta / pn;

      return true;
    }

  public:
    //! Construct the solver with the given options.
    //! \param opts Solver options.
    TrustRegionSolver( Options opts = Options() ) : m_opts( opts ) {}

    /**
     * @brief Solve trust-region subproblem: min ½pᵀHp + gᵀp s.t. ‖p‖ ≤ Δ
     *
     * @param g Gradient
     * @param H Hessian
     * @param delta Trust region radius
     * @param p [out] Solution
     * @param lambda [out] Regularization parameter used
     * @return true if successful
     */
    bool solve( Vector const & g, SparseMatrix const & H, Scalar delta, Vector & p, Scalar & lambda )
    {
      if ( delta <= 0 ) return false;

      switch ( m_opts.method )
      {
        case Method::DOGLEG: return solve_dogleg( g, H, delta, p );
        case Method::STEIHAUG_CG: return solve_steihaug_cg( g, H, delta, p );
        case Method::MORE_SORENSEN: return solve_more_sorensen( g, H, delta, p, lambda );
        case Method::REGULARIZED:
        default:
          try
          {
            SymmetricSolver<Scalar> solver( H, lambda );
            p             = solver.solve( -g );
            Scalar p_norm = p.norm();
            if ( p_norm > delta ) p *= delta / p_norm;
            return true;
          }
          catch ( ... )
          {
            return false;
          }
      }
    }

    //! Select the algorithm used by solve().
    //! \param m New method.
    void set_method( Method m ) { m_opts.method = m; }
  };

}  // namespace Utils

#endif

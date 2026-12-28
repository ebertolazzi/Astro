/*--------------------------------------------------------------------------*\
 |                                                                          |
 |  Copyright (C) 2007                                                      |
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
 |  Quaternionic orbital elements and Gauss variational equations.          |
 |  Ported (non-templated, no automatic differentiation) from the Astro     |
 |  project, Copyright (c) 2025, Davide Stocco and Enrico Bertolazzi,       |
 |  distributed under the BSD 2-Clause License.                             |
 |                                                                          |
\*--------------------------------------------------------------------------*/

// quaternionic elements, equazioni di Gauss ed equazioni del moto perturbato

#pragma once

#ifndef ASTRO_LOCAL_DYNAMICS_dot_HH
#define ASTRO_LOCAL_DYNAMICS_dot_HH

namespace AstroLib {

  //! Fixed size column vector of 4 reals (e.g. quaternion components, scalar first).
  using dvec4_t = Eigen::Matrix<real_type,4,1>;
  //! Fixed size 3x3 matrix of reals (rotation matrices).
  using dmat3_t = Eigen::Matrix<real_type,3,3>;

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  //!
  //! Quaternionic orbital elements \f$ [p,f,g,q_0,q_1,q_2,q_3,\theta] \f$.
  //!
  //! The orbital plane is described by the unit quaternion
  //! \f$ \mathbf{q}=[q_0,q_1,q_2,q_3] \f$ (scalar first) of the rotation from
  //! an *ideal frame* to the inertial frame (the columns of
  //! \f$ R(\mathbf{q}) \f$ are the ideal axes in inertial coordinates); the
  //! ideal frame
  //! \f$ \{\hat{x}_I,\hat{y}_I,\hat{h}\} \f$ whose third axis is the direction
  //! of the angular momentum and which never rotates about it (no twist).
  //! In the ideal frame the motion is planar and described by the planar
  //! equinoctial elements \f$ p \f$, \f$ f=e_{x_I} \f$, \f$ g=e_{y_I} \f$ and
  //! by the true longitude \f$ \theta \f$ measured from \f$ \hat{x}_I \f$.
  //! The elements are nonsingular for any eccentricity \f$ e<1 \f$ and any
  //! inclination (retrograde and equatorial orbits included).
  //!
  //! For \f$ \mathbf{q}=[\cos(i/2),\sin(i/2)\cos\Omega,\sin(i/2)\sin\Omega,0] \f$
  //! the ideal frame is the (prograde) equinoctial frame of Equinoctial,
  //! \f$ h=q_1/q_0 \f$, \f$ k=q_2/q_0 \f$ (the modified equinoctial elements
  //! are the Gibbs vector of the quaternion) and \f$ \theta=L \f$.
  //! The norm \f$ \|\mathbf{q}\|=1 \f$ is an invariant of the motion.
  //!
  //! \note A. Deprit, *Ideal frames for perturbed Keplerian motions*, Celestial
  //!       Mechanics 13, 1976; J. Pelaez, J. M. Hedo, P. Rodriguez de Andres,
  //!       *A special perturbation method in orbital dynamics*, Celestial
  //!       Mechanics and Dynamical Astronomy 97, 2007.
  //!
  struct Quaternionic {
    real_type p;     //!< semi-latus rectum \f$ p \f$ (length)
    real_type f;     //!< \f$ f=e_{x_I} \f$, component of the eccentricity vector along \f$ \hat{x}_I \f$ of the ideal frame
    real_type g;     //!< \f$ g=e_{y_I} \f$, component of the eccentricity vector along \f$ \hat{y}_I \f$ of the ideal frame
    real_type q0;    //!< scalar part \f$ q_0 \f$ of the unit quaternion
    real_type q1;    //!< vector part, first component \f$ q_1 \f$
    real_type q2;    //!< vector part, second component \f$ q_2 \f$
    real_type q3;    //!< vector part, third component \f$ q_3 \f$
    real_type theta; //!< true longitude \f$ \theta \f$ in the ideal frame, measured from \f$ \hat{x}_I \f$ (rad)
    //! Print the elements on `stream`.
    void
    info( std::ostream & stream ) const {
      fmt::print( stream,
        "p     = {}\n"
        "f     = {}\n"
        "g     = {}\n"
        "q     = [{}, {}, {}, {}]\n"
        "theta = {}\n",
        p, f, g, q0, q1, q2, q3, theta
      );
    }

    //!
    //! Check that the quaternionic elements are valid: all finite,
    //! \f$ p>0 \f$, \f$ f^2+g^2<1 \f$ (elliptic orbits) and unit
    //! quaternion, \f$ |\|\mathbf{q}\|-1|\le \mathrm{tol} \f$.
    //! \param[in] tol Tolerance on the unit norm of the quaternion.
    //! \note Ported from Astro-main/OrbitalElements.hh (Davide Stocco and Enrico Bertolazzi, BSD 2-Clause).
    //!
    bool
    sanity_check( real_type tol = 1e-8 ) const {
      using std::isfinite;
      if ( !isfinite(p) || p <= 0 ) return false;
      if ( !isfinite(f) || !isfinite(g) || f*f+g*g >= 1 ) return false;
      if ( !isfinite(theta) ) return false;
      real_type const n{ std::sqrt(q0*q0+q1*q1+q2*q2+q3*q3) };
      return isfinite(n) && std::abs(n-1) <= tol;
    }
  };

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  //! Alias of the struct Quaternionic (C-style typedef).
  typedef struct Quaternionic Quaternionic;

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  //!
  //! Rotation matrix of the quaternion \f$ \mathbf{q}=[q_0,q_1,q_2,q_3] \f$
  //! (scalar first), from the rotated frame to the reference frame.
  //! The matrix is divided by \f$ \|\mathbf{q}\|^2 \f$, so it is a proper
  //! rotation also if \f$ \mathbf{q} \f$ is not exactly unitary (it must be
  //! nonzero).
  //!
  dmat3_t quaternion_to_rotation( dvec4_t const & q );

  //!
  //! Unit quaternion (scalar first, nonnegative scalar part) of a rotation
  //! matrix (Eigen's Shepperd-type algorithm).
  //!
  dvec4_t rotation_to_quaternion( dmat3_t const & R );

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  //!
  //! Quaternionic elements to point and velocity, with
  //! \f$ w=1+f\cos\theta+g\sin\theta \f$, \f$ r=p/w \f$,
  //! \f$ \mathbf{R}=\mathbf{R}(\mathbf{q}) \f$ the rotation of the ideal frame:
  //! \f[
  //!   \mathbf{r}=r\,\mathbf{R}\,[\cos\theta,\sin\theta,0]^T,\qquad
  //!   \mathbf{v}=\sqrt{\mu/p}\,\mathbf{R}\,[-(\sin\theta+g),\cos\theta+f,0]^T .
  //! \f]
  //!
  void
  quaternionic_to_point_and_velocity(
    Quaternionic const & Q,
    real_type            muS,
    dvec3_t            & P,
    dvec3_t            & V
  );

  //!
  //! Point and velocity to quaternionic elements, \f$ \theta\in[0,2\pi) \f$.
  //! The ideal frame is the one obtained by the shortest rotation of the
  //! inertial \f$ z \f$-axis onto the orbit normal \f$ \hat{w} \f$, i.e.
  //! \f$ \mathbf{q}\propto[1+w_z,-w_y,w_x,0] \f$ (the prograde equinoctial
  //! frame), and the rotation by \f$ \pi \f$ about the \f$ x \f$-axis for
  //! retrograde equatorial orbits.
  //!
  //! \note For \f$ w_z<0 \f$ the scalar part is evaluated as
  //!       \f$ (w_x^2+w_y^2)/(1-w_z) \f$ (equal to \f$ 1+w_z \f$, without
  //!       cancellation) so that orbits arbitrarily close to
  //!       \f$ i=\pi \f$ keep full accuracy.
  //!
  void
  point_and_velocity_to_quaternionic(
    dvec3_t const & P,
    dvec3_t const & V,
    real_type       muS,
    Quaternionic  & Q
  );

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  //!
  //! Equinoctial elements and true longitude \f$ L \f$ to quaternionic
  //! elements (exact).  The ideal frame is the equinoctial frame:
  //! \f$ \mathbf{q}=[1,h,k,0]/s \f$ if prograde and
  //! \f$ \mathbf{q}=[h,1,0,k]/s \f$ if retrograde, with
  //! \f$ s=\sqrt{1+h^2+k^2} \f$ (sign chosen with \f$ q_0\ge0 \f$);
  //! \f$ p,f,g \f$ are unchanged and \f$ \theta=L \f$ (revolutions kept).
  //!
  void
  equinoctial_to_quaternionic(
    Equinoctial const & EQ,
    real_type           L,
    Quaternionic      & Q
  );

  //!
  //! Quaternionic elements to equinoctial elements and true longitude
  //! (exact).  The ideal frame differs from the equinoctial frame of
  //! \f$ \hat{w} \f$ by a rotation \f$ \psi \f$ about \f$ \hat{w} \f$ (twist),
  //! \f$ \psi={\rm atan2}(\hat{x}_I\cdot\hat{g},\hat{x}_I\cdot\hat{f}) \f$, so
  //! \f[
  //!   f_{EQ}=f\cos\psi-g\sin\psi,\quad g_{EQ}=f\sin\psi+g\cos\psi,\quad
  //!   L=\theta+\psi .
  //! \f]
  //! \f$ h,k \f$ are computed from \f$ \hat{w}=\mathbf{R}\hat{z} \f$ with the
  //! same convention of point_and_velocity_to_Equinoctial_and_Keplerian:
  //! retrograde representation iff \f$ w_z<0 \f$ (never singular).
  //! The revolutions of \f$ \theta \f$ are kept in \f$ L \f$.
  //!
  void
  quaternionic_to_equinoctial(
    Quaternionic const & Q,
    Equinoctial        & EQ,
    real_type          & L
  );

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  //!
  //! Equations of motion of a body orbiting a point mass \f$ \mu \f$
  //! perturbed by an acceleration \f$ \mathbf{a}=[a_r,a_t,a_n]^T \f$ (e.g.
  //! thrust over mass) given in the RTN frame of the current state
  //! (see point_and_velocity_to_Frenet_RTN).
  //!
  //! All the functions return the time derivative of the state in the
  //! ordering of the corresponding element set.
  //!

  //!
  //! Cartesian equations \f$ \dot{\mathbf{r}}=\mathbf{v} \f$,
  //! \f$ \dot{\mathbf{v}}=-\mu\mathbf{r}/r^3+\mathbf{R}_{RTN}\mathbf{a} \f$.
  //! \param[out] dX \f$ [\dot{\mathbf{r}};\dot{\mathbf{v}}] \f$
  //!
  void
  cartesian_eom(
    dvec3_t const & P,
    dvec3_t const & V,
    dvec3_t const & Trtn,
    real_type       muS,
    real_type       dX[6]
  );

  //!
  //! Gauss variational equations of the Keplerian elements
  //! \f$ [a,e,i,\Omega,\omega,M]^T \f$ with the *mean anomaly* \f$ M \f$
  //! (the eccentric and true anomalies are obtained with mean_anomaly_to_E).
  //! \warning Singular for \f$ e=0 \f$ and \f$ i=0,\pi \f$ (and defined for
  //!          elliptic orbits only): the function throws in these cases;
  //!          use the equinoctial or the quaternionic elements instead.
  //! \note R. H. Battin, *An Introduction to the Mathematics and Methods of
  //!       Astrodynamics*, AIAA Education Series, 1999, Section 10.3.
  //! \param[out] dX \f$ [\dot{a},\dot{e},\dot{i},\dot{\Omega},\dot{\omega},\dot{M}] \f$
  //!
  void
  keplerian_eom(
    Keplerian const & K,
    real_type         M,
    dvec3_t   const & Trtn,
    real_type         muS,
    real_type         dX[6]
  );

  //!
  //! Gauss variational equations of the modified equinoctial elements
  //! \f$ [p,f,g,h,k,L]^T \f$ (true longitude \f$ L \f$), with
  //! \f$ w=1+f\cos L+g\sin L \f$, \f$ s^2=1+h^2+k^2 \f$,
  //! \f$ \chi=h\sin L-k\cos L \f$:
  //! \f[
  //! \begin{array}{ll}
  //! \dot{p}=2\sqrt{p/\mu}\,(p/w)\,a_t, &
  //! \dot{f}=\sqrt{p/\mu}\left(a_r\sin L+((w+1)\cos L+f)a_t/w-g\chi a_n/w\right),\\[1ex]
  //! \dot{h}=\sqrt{p/\mu}\,s^2\cos L\,a_n/(2w), &
  //! \dot{g}=\sqrt{p/\mu}\left(-a_r\cos L+((w+1)\sin L+g)a_t/w+f\chi a_n/w\right),\\[1ex]
  //! \dot{k}=\sqrt{p/\mu}\,s^2\sin L\,a_n/(2w), &
  //! \dot{L}=\sqrt{\mu p}\,(w/p)^2+\sqrt{p/\mu}\,\chi a_n/w .
  //! \end{array}
  //! \f]
  //! For retrograde elements (EQ.retrograde) the equations of
  //! equinoctial_matrix are used (\f$ \chi=Ih\sin L-k\cos L \f$,
  //! \f$ \dot{h}\to I\dot{h} \f$, \f$ I=-1 \f$); for \f$ I=+1 \f$ they are
  //! identical to the equations above.
  //! \note M. J. H. Walker, B. Ireland, J. Owens, *A set of modified
  //!       equinoctial orbit elements*, Celestial Mechanics 36, 1985
  //!       (and the 1986 erratum).
  //! \param[out] dX \f$ [\dot{p},\dot{f},\dot{g},\dot{h},\dot{k},\dot{L}] \f$
  //!
  void
  equinoctial_eom(
    Equinoctial const & EQ,
    real_type           L,
    dvec3_t     const & Trtn,
    real_type           muS,
    real_type           dX[6]
  );

  //!
  //! Equations of motion of the quaternionic elements.  The in-plane
  //! elements obey the planar equinoctial equations (in the ideal frame the
  //! out-of-plane acceleration produces no twist), the ideal frame rotates
  //! about the radial direction
  //! \f$ \hat{r}_I=[\cos\theta,\sin\theta,0]^T \f$ with angular velocity
  //! \f$ \boldsymbol{\omega}_I=(r\,a_n/h)\,\hat{r}_I \f$, \f$ h=\sqrt{\mu p} \f$:
  //! \f[
  //! \begin{array}{ll}
  //! \dot{p}=2\sqrt{p/\mu}\,(p/w)\,a_t, &
  //! \dot{\mathbf{q}}=\tfrac12\,\mathbf{q}\otimes[0;\boldsymbol{\omega}_I],\\[1ex]
  //! \dot{f}=\sqrt{p/\mu}\left(a_r\sin\theta+((w+1)\cos\theta+f)a_t/w\right), &
  //! \dot{\theta}=\sqrt{\mu p}\,(w/p)^2,\\[1ex]
  //! \dot{g}=\sqrt{p/\mu}\left(-a_r\cos\theta+((w+1)\sin\theta+g)a_t/w\right), &
  //! \end{array}
  //! \f]
  //! with \f$ w=1+f\cos\theta+g\sin\theta \f$.  Nonsingular for any
  //! inclination and \f$ e<1 \f$; \f$ \mathbf{q}\cdot\dot{\mathbf{q}}=0 \f$,
  //! i.e. the norm of \f$ \mathbf{q} \f$ is preserved.
  //! \param[out] dX \f$ [\dot{p},\dot{f},\dot{g},\dot{q}_0,\dot{q}_1,\dot{q}_2,\dot{q}_3,\dot{\theta}] \f$
  //!
  void
  quaternionic_eom(
    Quaternionic const & Q,
    dvec3_t      const & Trtn,
    real_type            muS,
    real_type            dX[8]
  );

}

#endif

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
\*--------------------------------------------------------------------------*/

#pragma once

#ifndef ASTRO_LOCAL_ROCKET_dot_HH
#define ASTRO_LOCAL_ROCKET_dot_HH

#ifndef ASTRO_dot_HH
  #include "Astro.hh"
#endif

namespace AstroLib {

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  //!
  //! Right hand side of the equations of motion of a spacecraft in Cartesian
  //! coordinates under the attraction of a central body and a thrust given in
  //! the RTN (radial, transversal, normal) frame:
  //! \f[
  //!   \dot{\mathbf{r}}=\mathbf{v},\qquad
  //!   \dot{\mathbf{v}}=-\mu\,\mathbf{r}/r^3+\mathbf{T}/m,\qquad
  //!   \mathbf{T}=T_r\hat{r}+T_t\hat{t}+T_n\hat{n}
  //! \f]
  //! with the RTN frame given by point_and_velocity_to_Frenet_RTN().
  //!
  //! \param[in]  Thrust_r radial component of the thrust (force)
  //! \param[in]  Thrust_t transversal component of the thrust
  //! \param[in]  Thrust_n normal component of the thrust
  //! \param[in]  m        mass of the spacecraft
  //! \param[in]  mu       gravitational parameter of the central body
  //! \param[in]  Z        state \f$ (x,y,z,v_x,v_y,v_z) \f$ (6 values)
  //! \param[out] res      time derivative of the state (6 values)
  //!
  //! Units must be consistent (thrust/m is an acceleration).
  //!
  void
  odeXYZ(
    real_type       Thrust_r,
    real_type       Thrust_t,
    real_type       Thrust_n,
    real_type       m,
    real_type       mu,
    real_type const Z[],
    real_type       res[]
  );

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  //!
  //! Right hand side of the equations of motion in modified equinoctial
  //! elements Z = (p,f,g,h,k,L) under a thrust given in the RTN frame
  //! (Gauss variational equations, see equinoctial_matrix()):
  //! \f$ \dot{Z}=A\,(T_r,T_t,T_n)^T/m+(0,0,0,0,0,b)^T \f$.
  //!
  //! \param[in]  Thrust_r   radial component of the thrust (force)
  //! \param[in]  Thrust_t   transversal component of the thrust
  //! \param[in]  Thrust_n   normal component of the thrust
  //! \param[in]  m          mass of the spacecraft
  //! \param[in]  mu         gravitational parameter of the central body
  //! \param[in]  Z          elements \f$ (p,f,g,h,k,L) \f$ (6 values, \f$ L \f$ true longitude in rad)
  //! \param[out] res        time derivative of `Z` (6 values)
  //! \param[in]  retrograde `true` if the elements are in the retrograde representation (see Equinoctial)
  //!
  void
  odeEQ(
    real_type       Thrust_r,
    real_type       Thrust_t,
    real_type       Thrust_n,
    real_type       m,
    real_type       mu,
    real_type const Z[],
    real_type       res[],
    bool            retrograde = false
  );
}

#endif

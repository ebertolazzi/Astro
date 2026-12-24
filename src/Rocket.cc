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

#include "Astro.hh"

#ifdef __clang__
#pragma clang diagnostic ignored "-Wglobal-constructors"
#endif

namespace AstroLib {

  void
  odeXYZ(
    real_type       Thrust_r,
    real_type       Thrust_t,
    real_type       Thrust_n,
    real_type       m,
    real_type       mu,
    real_type const Z[],
    real_type       res[]
  ) {

    real_type x  = Z[0];
    real_type y  = Z[1];
    real_type z  = Z[2];
    real_type vx = Z[3];
    real_type vy = Z[4];
    real_type vz = Z[5];

    dvec3_t Dr, Dt, Dn;
    dvec3_t P, V;

    P.coeffRef(0) = x;  P.coeffRef(1) = y;  P.coeffRef(2) = z;
    V.coeffRef(0) = vx; V.coeffRef(1) = vy; V.coeffRef(2) = vz;
    point_and_velocity_to_Frenet_RTN( P, V, Dr, Dt, Dn );

    dvec3_t Thrust = Thrust_r*Dr+Thrust_t*Dt+Thrust_n*Dn;
    real_type r2   = P.squaredNorm();
    real_type r    = sqrt(r2);
    real_type mur3 = (mu/r2)/r;

    res[0] = vx;
    res[1] = vy;
    res[2] = vz;
    res[3] = Thrust.coeff(0)/m - mur3*x;
    res[4] = Thrust.coeff(1)/m - mur3*y;
    res[5] = Thrust.coeff(2)/m - mur3*z;
  }

  //!
  //! Right hand side of the equations of motion in modified equinoctial
  //! elements Z = (p,f,g,h,k,L) under a thrust given in the RTN frame
  //! (Gauss variational equations, see equinoctial_matrix).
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
    bool            retrograde
  ) {
    Equinoctial const EQ{ Z[0], Z[1], Z[2], Z[3], Z[4], retrograde };
    real_type A[6][3];
    real_type b = equinoctial_matrix( EQ, Z[5], mu, A );
    for ( int i{0}; i < 6; ++i )
      res[i] = ( A[i][0]*Thrust_r + A[i][1]*Thrust_t + A[i][2]*Thrust_n ) / m;
    res[5] += b;
  }
}

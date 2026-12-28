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

//
// Quaternionic orbital elements and Gauss variational equations.
// Ported (non-templated, no automatic differentiation) from the Astro
// project, Copyright (c) 2025, Davide Stocco and Enrico Bertolazzi,
// distributed under the BSD 2-Clause License.
//

#include "Astro.hh"

#ifdef __clang__
#pragma clang diagnostic ignored "-Wglobal-constructors"
#endif

namespace AstroLib {

  using std::sqrt;
  using std::sin;
  using std::cos;
  using std::atan2;

  dmat3_t
  quaternion_to_rotation( dvec4_t const & q ) {
    real_type q00{q.coeff(0)*q.coeff(0)};
    real_type q11{q.coeff(1)*q.coeff(1)};
    real_type q22{q.coeff(2)*q.coeff(2)};
    real_type q33{q.coeff(3)*q.coeff(3)};
    real_type q01{q.coeff(0)*q.coeff(1)};
    real_type q02{q.coeff(0)*q.coeff(2)};
    real_type q03{q.coeff(0)*q.coeff(3)};
    real_type q12{q.coeff(1)*q.coeff(2)};
    real_type q13{q.coeff(1)*q.coeff(3)};
    real_type q23{q.coeff(2)*q.coeff(3)};
    dmat3_t R;
    R << q00+q11-q22-q33, 2*(q12-q03),       2*(q13+q02),
         2*(q12+q03),     q00-q11+q22-q33,   2*(q23-q01),
         2*(q13-q02),     2*(q23+q01),       q00-q11-q22+q33;
    return R / (q00+q11+q22+q33);
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  dvec4_t
  rotation_to_quaternion( dmat3_t const & R ) {
    Eigen::Quaternion<real_type> quat(R);
    dvec4_t q;
    q << quat.w(), quat.x(), quat.y(), quat.z();
    if ( q.coeff(0) < 0 ) q = -q;
    return q;
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  void
  quaternionic_to_point_and_velocity(
    Quaternionic const & Q,
    real_type            muS,
    dvec3_t            & P,
    dvec3_t            & V
  ) {
    Utils::Check(
      Q.p > 0 && muS > 0,
      "quaternionic_to_point_and_velocity, p = {}, mu = {}\n", Q.p, muS
    );
    real_type cosT = cos(Q.theta);
    real_type sinT = sin(Q.theta);
    real_type r    = Q.p/(1+Q.f*cosT+Q.g*sinT);
    real_type v    = sqrt(muS/Q.p);
    dvec4_t   q;
    q << Q.q0, Q.q1, Q.q2, Q.q3;
    dmat3_t   R = quaternion_to_rotation( q );
    P = r*( cosT*R.col(0) + sinT*R.col(1) );
    V = v*( -(sinT+Q.g)*R.col(0) + (cosT+Q.f)*R.col(1) );
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  void
  point_and_velocity_to_quaternionic(
    dvec3_t const & P,
    dvec3_t const & V,
    real_type       muS,
    Quaternionic  & Q
  ) {
    dvec3_t   n  = P.cross(V);
    real_type n2 = n.squaredNorm();
    real_type r  = P.norm();
    Utils::Check(
      n2 > 0 && r > 0 && muS > 0,
      "point_and_velocity_to_quaternionic, |r x v|^2 = {}, |r| = {}, mu = {}\n",
      n2, r, muS
    );

    dvec3_t ecc = V.cross(n) / muS - P / r;
    n /= sqrt(n2);

    // shortest rotation from the z-axis to n: q = [1+n_z, z x n] (normalized),
    // 1+n_z = (n_x^2+n_y^2)/(1-n_z) if n_z<0 to avoid the cancellation
    real_type nxy2 = n.coeff(0)*n.coeff(0) + n.coeff(1)*n.coeff(1);
    dvec4_t   q;
    q << (n.coeff(2) < 0 ? nxy2/(1-n.coeff(2)) : 1+n.coeff(2)),
         -n.coeff(1), n.coeff(0), 0;
    if ( q.squaredNorm() < 1e-200 ) q << 0, 1, 0, 0; // retrograde equatorial orbit
    q.normalize();

    // planar elements in the ideal frame
    dmat3_t R  = quaternion_to_rotation( q );
    dvec3_t eI = R.transpose()*ecc;
    dvec3_t rI = R.transpose()*P;

    Q.p     = n2/muS;
    Q.f     = eI.coeff(0);
    Q.g     = eI.coeff(1);
    Q.q0    = q.coeff(0);
    Q.q1    = q.coeff(1);
    Q.q2    = q.coeff(2);
    Q.q3    = q.coeff(3);
    Q.theta = atan2( rI.coeff(1), rI.coeff(0) );
    angle_in_range( Q.theta );
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  void
  equinoctial_to_quaternionic(
    Equinoctial const & EQ,
    real_type           L,
    Quaternionic      & Q
  ) {
    // equinoctial frame = R_pro(h,k)           with q = [1,h,k,0]/s
    //                   = R_pro(-h,-k) Rx(pi)  with q = [h,1,0,k]/s  (retrograde)
    real_type h = EQ.h;
    real_type k = EQ.k;
    dvec4_t   q;
    if ( EQ.retrograde ) q << h, 1, 0, k;
    else                 q << 1, h, k, 0;
    q.normalize();
    if ( q.coeff(0) < 0 ) q = -q;
    Q.p     = EQ.p;
    Q.f     = EQ.f;
    Q.g     = EQ.g;
    Q.q0    = q.coeff(0);
    Q.q1    = q.coeff(1);
    Q.q2    = q.coeff(2);
    Q.q3    = q.coeff(3);
    Q.theta = L;
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  void
  quaternionic_to_equinoctial(
    Quaternionic const & Q,
    Equinoctial        & EQ,
    real_type          & L
  ) {
    dvec4_t q;
    q << Q.q0, Q.q1, Q.q2, Q.q3;
    dmat3_t R = quaternion_to_rotation( q );

    // orbit normal and (h,k), see point_and_velocity_to_Equinoctial_and_Keplerian
    dvec3_t w = R.col(2);
    EQ.retrograde = w.coeff(2) < 0;
    real_type den = 1 + (EQ.retrograde ? -w.coeff(2) : w.coeff(2)); // in [1,2]
    EQ.h = -w.coeff(1)/den;
    EQ.k =  w.coeff(0)/den;
    EQ.p = Q.p;

    // twist of the ideal frame with respect to the equinoctial frame
    real_type F[3], G[3], W[3];
    equinoctial_to_reference( EQ, F, G, W );
    dvec3_t   Fv( F[0], F[1], F[2] ), Gv( G[0], G[1], G[2] );
    dvec3_t   xI  = R.col(0);
    real_type psi = atan2( xI.dot(Gv), xI.dot(Fv) );
    real_type cp  = cos(psi);
    real_type sp  = sin(psi);

    EQ.f = Q.f*cp - Q.g*sp;
    EQ.g = Q.f*sp + Q.g*cp;
    L    = Q.theta + psi;
  }

  void
  cartesian_eom(
    dvec3_t const & P,
    dvec3_t const & V,
    dvec3_t const & Trtn,
    real_type       muS,
    real_type       dX[6]
  ) {
    dvec3_t Dr, Dt, Dn;
    point_and_velocity_to_Frenet_RTN( P, V, Dr, Dt, Dn );
    real_type r    = P.norm();
    real_type mur3 = (muS/(r*r))/r;
    dvec3_t   acc  = -mur3*P + Trtn.coeff(0)*Dr + Trtn.coeff(1)*Dt + Trtn.coeff(2)*Dn;
    for ( int i{0}; i < 3; ++i ) { dX[i] = V.coeff(i); dX[i+3] = acc.coeff(i); }
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  void
  keplerian_eom(
    Keplerian const & K,
    real_type         M,
    dvec3_t   const & Trtn,
    real_type         muS,
    real_type         dX[6]
  ) {
    real_type a   = K.a;
    real_type e   = K.e;
    real_type s_i = sin(K.i);
    Utils::Check(
      a > 0 && e > 0 && e < 1 && s_i != 0 && muS > 0,
      "keplerian_eom, singular or not elliptic orbit:"
      "\na = {}, e = {}, i = {}, mu = {}\n", a, e, K.i, muS
    );

    real_type eta = sqrt(1-e*e);                  // sqrt(1-e^2)
    real_type p   = a*eta*eta;                    // semi-latus rectum
    real_type h   = sqrt(muS*p);                  // angular momentum
    real_type n   = sqrt(muS/(a*a*a));            // mean motion
    real_type E   = mean_anomaly_to_E( M, e );
    real_type nu  = eccentric_anomaly_to_true_anomaly( E, e );
    real_type c_nu = cos(nu);
    real_type s_nu = sin(nu);
    real_type r   = p/(1+e*c_nu);
    real_type u   = K.omega + nu;                 // argument of latitude
    real_type s_u = sin(u);
    real_type c_u = cos(u);
    real_type a_r = Trtn.coeff(0);
    real_type a_t = Trtn.coeff(1);
    real_type a_n = Trtn.coeff(2);

    real_type Omega_dot = r*s_u*a_n/(h*s_i);
    dX[0] = 2*a*a/h*(e*s_nu*a_r + p/r*a_t);                              // da/dt
    dX[1] = (p*s_nu*a_r + ((p+r)*c_nu + r*e)*a_t)/h;                     // de/dt
    dX[2] = r*c_u*a_n/h;                                                 // di/dt
    dX[3] = Omega_dot;                                                   // dOmega/dt
    dX[4] = (-p*c_nu*a_r + (p+r)*s_nu*a_t)/(h*e) - cos(K.i)*Omega_dot;   // domega/dt
    dX[5] = n + eta/(h*e)*((p*c_nu - 2*e*r)*a_r - (p+r)*s_nu*a_t);       // dM/dt
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  void
  equinoctial_eom(
    Equinoctial const & EQ,
    real_type           L,
    dvec3_t     const & Trtn,
    real_type           muS,
    real_type           dX[6]
  ) {
    Utils::Check(
      EQ.p > 0 && muS > 0,
      "equinoctial_eom, p = {}, mu = {}\n", EQ.p, muS
    );
    // same equations (and ordering) of the Gauss equations of the Astro
    // project for I=+1, with the retrograde factor of equinoctial_matrix
    real_type A[6][3];
    real_type b = equinoctial_matrix( EQ, L, muS, A );
    for ( int i{0}; i < 6; ++i )
      dX[i] = A[i][0]*Trtn.coeff(0) + A[i][1]*Trtn.coeff(1) + A[i][2]*Trtn.coeff(2);
    dX[5] += b;
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  void
  quaternionic_eom(
    Quaternionic const & Q,
    dvec3_t      const & Trtn,
    real_type            muS,
    real_type            dX[8]
  ) {
    Utils::Check(
      Q.p > 0 && muS > 0,
      "quaternionic_eom, p = {}, mu = {}\n", Q.p, muS
    );
    real_type p   = Q.p;
    real_type f   = Q.f;
    real_type g   = Q.g;
    real_type s_t = sin(Q.theta);
    real_type c_t = cos(Q.theta);
    real_type a_r = Trtn.coeff(0);
    real_type a_t = Trtn.coeff(1);
    real_type a_n = Trtn.coeff(2);

    real_type w = 1+f*c_t+g*s_t;
    real_type q = sqrt(p/muS);

    // angular velocity of the ideal frame, in the ideal frame:
    // (r a_n/h) [cos(theta), sin(theta), 0],  r/h = (p/w)/sqrt(mu p) = sqrt(p/mu)/w
    real_type omega = q/w*a_n;
    real_type w1    = omega*c_t;
    real_type w2    = omega*s_t;

    dX[0] = 2*q*p/w*a_t;                               // dp/dt
    dX[1] = q*( a_r*s_t + ((w+1)*c_t+f)*a_t/w);        // df/dt
    dX[2] = q*(-a_r*c_t + ((w+1)*s_t+g)*a_t/w);        // dg/dt
    dX[3] = -(Q.q1*w1 + Q.q2*w2)/2;                    // dq0/dt
    dX[4] =  (Q.q0*w1 - Q.q3*w2)/2;                    // dq1/dt
    dX[5] =  (Q.q0*w2 + Q.q3*w1)/2;                    // dq2/dt
    dX[6] =  (Q.q1*w2 - Q.q2*w1)/2;                    // dq3/dt
    dX[7] = sqrt(muS*p)*power2(w/p);                   // dtheta/dt
  }

}

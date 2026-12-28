% ASTRODYNAMICS  Quaternions and equations of motion of the orbital elements.
%
% Static functions wrapping include/Astro/Dynamics.hxx: conversion between
% quaternions and rotation matrices, quaternionic elements (p,f,g,q0..q3,theta)
% and equations of motion (Cartesian, Keplerian, equinoctial and quaternionic)
% under a perturbing acceleration expressed in the RTN frame. Ported from the
% library Astro of Davide Stocco (https://github.com/StoccoDavide/Astro).
%
%   Q  = AstroDynamics.point_and_velocity_to_quaternionic( P, V, muS );
%   dX = AstroDynamics.quaternionic_eom( Q, [0;1e-6;0], muS );
%
% Vectors are 3 x N matrices (one column for each item), the fields of the
% structs can be vectors.
%
% See also Astro, AstroKepler, AstroRocket.
%

% Part of the MATLAB toolbox of Astro (https://github.com/ebertolazzi/Astro)
% Copyright (c) Enrico Bertolazzi 2016-2026. All rights reserved.
% See the file license.txt for more details.

classdef AstroDynamics

  methods (Static)

    function Q = make_quaternionic( p, f, g, q0, q1, q2, q3, theta )
      % MAKE_QUATERNIONIC  Struct with the quaternionic elements.
      %
      %   Q = AstroDynamics.make_quaternionic( p, f, g, q0, q1, q2, q3, theta )
      %
      % p: semi-latus rectum; f, g: components of the eccentricity vector along
      % the axes x_I, y_I of the ideal frame; q0..q3: unit quaternion (scalar
      % part q0) of the rotation from the ideal frame to the inertial frame;
      % theta: true longitude in the ideal frame, measured from x_I [rad].
      Q = struct( 'p', p, 'f', f, 'g', g, 'q0', q0, 'q1', q1, 'q2', q2, 'q3', q3, 'theta', theta );
    end
    % - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
    function R = quaternion_to_rotation( q )
      % QUATERNION_TO_ROTATION  Rotation matrix of the unit quaternion q.
      %
      %   R = AstroDynamics.quaternion_to_rotation( q )
      %
      % q is 4 x N (q0 q1 q2 q3, scalar part first); R is 3 x 3 (3 x 3 x N for
      % N > 1).
      R = AstroDynamicsMexWrapper( 'quaternion_to_rotation', q );
    end
    % - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
    function q = rotation_to_quaternion( R )
      % ROTATION_TO_QUATERNION  Unit quaternion of a rotation matrix.
      %
      %   q = AstroDynamics.rotation_to_quaternion( R )
      %
      % R is 3 x 3 (or 3 x 3 x N); q is 4 x N. The sign of q is the one chosen
      % by the C++ function (q and -q are the same rotation).
      q = AstroDynamicsMexWrapper( 'rotation_to_quaternion', R );
    end
    % - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
    function [P,V] = quaternionic_to_point_and_velocity( Q, muS )
      % QUATERNIONIC_TO_POINT_AND_VELOCITY  Cartesian state from the quaternionic elements.
      %
      %   [P,V] = AstroDynamics.quaternionic_to_point_and_velocity( Q, muS )
      %
      % Q is a struct with the fields p,f,g,q0,q1,q2,q3,theta (see
      % AstroDynamics.make_quaternionic); the fields can be scalars or vectors.
      % P and V are 3 x N.
      [P,V] = AstroDynamicsMexWrapper( 'quaternionic_to_point_and_velocity', Q, muS );
    end
    % - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
    function Q = point_and_velocity_to_quaternionic( P, V, muS )
      % POINT_AND_VELOCITY_TO_QUATERNIONIC  Quaternionic elements from the Cartesian state.
      %
      %   Q = AstroDynamics.point_and_velocity_to_quaternionic( P, V, muS )
      %
      % P and V are 3 x N; the result is a struct Q.
      Q = AstroDynamicsMexWrapper( 'point_and_velocity_to_quaternionic', P, V, muS );
    end
    % - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
    function Q = equinoctial_to_quaternionic( EQ, L )
      % EQUINOCTIAL_TO_QUATERNIONIC  Quaternionic elements from the equinoctial elements.
      %
      %   Q = AstroDynamics.equinoctial_to_quaternionic( EQ, L )
      %
      % EQ is a struct with the equinoctial elements (fields
      % p,f,g,h,k,retrograde); the fields can be scalars or vectors. L is the
      % true longitude [rad].
      Q = AstroDynamicsMexWrapper( 'equinoctial_to_quaternionic', EQ, L );
    end
    % - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
    function [EQ,L] = quaternionic_to_equinoctial( Q )
      % QUATERNIONIC_TO_EQUINOCTIAL  Equinoctial elements from the quaternionic elements.
      %
      %   [EQ,L] = AstroDynamics.quaternionic_to_equinoctial( Q )
      %
      % Q is a struct with the fields p,f,g,q0,q1,q2,q3,theta (see
      % AstroDynamics.make_quaternionic); the fields can be scalars or vectors.
      % L is the true longitude [rad].
      [EQ,L] = AstroDynamicsMexWrapper( 'quaternionic_to_equinoctial', Q );
    end
    % - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
    function dX = cartesian_eom( P, V, Trtn, muS )
      % CARTESIAN_EOM  Equations of motion in Cartesian coordinates.
      %
      %   dX = AstroDynamics.cartesian_eom( P, V, Trtn, muS )
      %
      % Right hand side dX = [V; -muS*P/|P|^3 + T] of the equations of motion
      % under the perturbing acceleration Trtn given in the RTN frame (radial,
      % transversal, normal; 3 x N). P, V: 3 x N; dX is 6 x N.
      dX = AstroDynamicsMexWrapper( 'cartesian_eom', P, V, Trtn, muS );
    end
    % - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
    function dX = keplerian_eom( K, M, Trtn, muS )
      % KEPLERIAN_EOM  Equations of motion of the Keplerian elements and the mean anomaly.
      %
      %   dX = AstroDynamics.keplerian_eom( K, M, Trtn, muS )
      %
      % K is a struct with the Keplerian elements (fields a,e,i,Omega,omega);
      % the fields can be scalars or vectors. M is the mean anomaly [rad], Trtn
      % the perturbing acceleration in the RTN frame (3 x N). dX is 6 x N: time
      % derivatives of (a,e,i,Omega,omega,M).
      dX = AstroDynamicsMexWrapper( 'keplerian_eom', K, M, Trtn, muS );
    end
    % - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
    function dX = equinoctial_eom( EQ, L, Trtn, muS )
      % EQUINOCTIAL_EOM  Equations of motion of the equinoctial elements and the true longitude.
      %
      %   dX = AstroDynamics.equinoctial_eom( EQ, L, Trtn, muS )
      %
      % EQ is a struct with the equinoctial elements (fields
      % p,f,g,h,k,retrograde); the fields can be scalars or vectors. L is the
      % true longitude [rad], Trtn the perturbing acceleration in the RTN frame
      % (3 x N). dX is 6 x N: time derivatives of (p,f,g,h,k,L).
      dX = AstroDynamicsMexWrapper( 'equinoctial_eom', EQ, L, Trtn, muS );
    end
    % - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
    function dX = quaternionic_eom( Q, Trtn, muS )
      % QUATERNIONIC_EOM  Equations of motion of the quaternionic elements.
      %
      %   dX = AstroDynamics.quaternionic_eom( Q, Trtn, muS )
      %
      % Q is a struct with the fields p,f,g,q0,q1,q2,q3,theta (see
      % AstroDynamics.make_quaternionic); the fields can be scalars or vectors.
      % Trtn is the perturbing acceleration in the RTN frame (3 x N). dX is 8 x
      % N: time derivatives of (p,f,g,q0,q1,q2,q3,theta).
      dX = AstroDynamicsMexWrapper( 'quaternionic_eom', Q, Trtn, muS );
    end
    % - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
    function ok = quaternionic_sanity_check( Q, varargin )
      % QUATERNIONIC_SANITY_CHECK  True if the quaternionic elements are admissible.
      %
      %   ok = AstroDynamics.quaternionic_sanity_check( Q [, tol] )
      %
      % Checks p>0, f^2+g^2<1, finite values and |q|=1 within tol (default
      % 1e-8). Q is a struct with the fields p,f,g,q0,q1,q2,q3,theta (see
      % AstroDynamics.make_quaternionic); the fields can be scalars or vectors.
      ok = AstroDynamicsMexWrapper( 'quaternionic_sanity_check', Q, varargin{:} );
    end
    % - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
    function txt = quaternionic_info( Q )
      % QUATERNIONIC_INFO  Text describing the quaternionic elements.
      %
      %   txt = AstroDynamics.quaternionic_info( Q )
      %
      % Q must contain a single set of elements.
      txt = AstroDynamicsMexWrapper( 'quaternionic_info', Q );
    end

  end

end

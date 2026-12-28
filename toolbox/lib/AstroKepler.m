% ASTROKEPLER  Keplerian orbits: anomalies, element conversions, RTN frames.
%
% Static functions (nothing to instantiate) wrapping the free functions of
% include/Astro/Kepler.hxx. Example:
%
%   K  = AstroKepler.make_keplerian( 1.5, 0.1, 0.2, 0.3, 0.4 );
%   EQ = AstroKepler.from_Keplerian_to_Equinoctial( K );
%   [P,V] = AstroKepler.equinoctial_to_point_and_velocity( EQ, 1.2, AstroUnits.muSun_UA3DAY2 );
%
% Conventions
%
% - Equinoctial elements: struct EQ with fields p, f, g, h, k and retrograde
%   (see AstroKepler.make_equinoctial); Keplerian elements: struct K with
%   fields a, e, i, Omega, omega (see AstroKepler.make_keplerian). The fields of
%   the structs can be vectors: the functions are then evaluated item by item
%   (a scalar field or argument is repeated).
% - Vectors are 3 x N matrices (one column for each item); a 3 x 3 matrix is
%   3 x 3 x N for N > 1. Angles are in radians; muS is the gravitational
%   parameter of the attractor, in units consistent with lengths and times.
%
% See also Astro, AstroDynamics, AstroUnits.
%

% Part of the MATLAB toolbox of Astro (https://github.com/ebertolazzi/Astro)
% Copyright (c) Enrico Bertolazzi 2016-2026. All rights reserved.
% See the file license.txt for more details.

classdef AstroKepler

  methods (Static)

    function EQ = make_equinoctial( p, f, g, h, k, varargin )
      % MAKE_EQUINOCTIAL  Struct with the equinoctial elements.
      %
      %   EQ = AstroKepler.make_equinoctial( p, f, g, h, k [, retrograde] )
      %
      % The struct has the fields p, f, g, h, k and retrograde (logical,
      % default false). p = a(1-e^2), f = e cos(omega+I Omega), g = e
      % sin(omega+I Omega), h = tan^I(i/2) cos(Omega), k = tan^I(i/2)
      % sin(Omega), I = +1 (prograde) or -1 (retrograde).
      if numel( varargin ) > 0, retrograde = varargin{1}; else, retrograde = false; end
      EQ = struct( 'p', p, 'f', f, 'g', g, 'h', h, 'k', k, 'retrograde', logical( retrograde ) );
    end
    % - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
    function K = make_keplerian( a, e, i, Omega, omega )
      % MAKE_KEPLERIAN  Struct with the Keplerian elements.
      %
      %   K = AstroKepler.make_keplerian( a, e, i, Omega, omega )
      %
      % a: semi-major axis (negative for hyperbolic orbits); e: eccentricity;
      % i: inclination [rad]; Omega: longitude of the ascending node [rad];
      % omega: argument of the periapsis [rad].
      K = struct( 'a', a, 'e', e, 'i', i, 'Omega', Omega, 'omega', omega );
    end
    % - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
    function res = mean_anomaly_to_E( M, e )
      % MEAN_ANOMALY_TO_E  Convert the mean anomaly M into the eccentric anomaly E.
      %
      %   res = AstroKepler.mean_anomaly_to_E( M, e )
      %
      % M [rad] and the eccentricity e are arrays of the same size or one of
      % them is a scalar. Intended for elliptic (e<1) orbits; the range of the
      % result and the treatment of the revolutions are those of the C++
      % function (see include/Astro/Kepler.hxx).
      res = AstroKeplerMexWrapper( 'mean_anomaly_to_E', M, e );
    end
    % - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
    function res = mean_anomaly_to_H( M, e )
      % MEAN_ANOMALY_TO_H  Convert the mean anomaly M into the hyperbolic anomaly H.
      %
      %   res = AstroKepler.mean_anomaly_to_H( M, e )
      %
      % M [rad] and the eccentricity e are arrays of the same size or one of
      % them is a scalar. Intended for hyperbolic (e>1) orbits; the range of
      % the result and the treatment of the revolutions are those of the C++
      % function (see include/Astro/Kepler.hxx).
      res = AstroKeplerMexWrapper( 'mean_anomaly_to_H', M, e );
    end
    % - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
    function res = eccentric_anomaly_to_true_anomaly( E, e )
      % ECCENTRIC_ANOMALY_TO_TRUE_ANOMALY  Convert the eccentric anomaly E into the true anomaly theta.
      %
      %   res = AstroKepler.eccentric_anomaly_to_true_anomaly( E, e )
      %
      % E [rad] and the eccentricity e are arrays of the same size or one of
      % them is a scalar. Intended for elliptic (e<1) orbits; the range of the
      % result and the treatment of the revolutions are those of the C++
      % function (see include/Astro/Kepler.hxx).
      res = AstroKeplerMexWrapper( 'eccentric_anomaly_to_true_anomaly', E, e );
    end
    % - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
    function res = E_to_true_anomaly( E, e )
      % E_TO_TRUE_ANOMALY  Convert the eccentric anomaly E into the true anomaly theta.
      %
      %   res = AstroKepler.E_to_true_anomaly( E, e )
      %
      % E [rad] and the eccentricity e are arrays of the same size or one of
      % them is a scalar. Intended for elliptic (e<1) orbits; the range of the
      % result and the treatment of the revolutions are those of the C++
      % function (see include/Astro/Kepler.hxx).
      res = AstroKeplerMexWrapper( 'E_to_true_anomaly', E, e );
    end
    % - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
    function res = H_to_true_anomaly( H, e )
      % H_TO_TRUE_ANOMALY  Convert the hyperbolic anomaly H into the true anomaly theta.
      %
      %   res = AstroKepler.H_to_true_anomaly( H, e )
      %
      % H [rad] and the eccentricity e are arrays of the same size or one of
      % them is a scalar. Intended for hyperbolic (e>1) orbits; the range of
      % the result and the treatment of the revolutions are those of the C++
      % function (see include/Astro/Kepler.hxx).
      res = AstroKeplerMexWrapper( 'H_to_true_anomaly', H, e );
    end
    % - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
    function res = true_anomaly_to_mean_anomaly( theta, e )
      % TRUE_ANOMALY_TO_MEAN_ANOMALY  Convert the true anomaly theta into the mean anomaly M.
      %
      %   res = AstroKepler.true_anomaly_to_mean_anomaly( theta, e )
      %
      % theta [rad] and the eccentricity e are arrays of the same size or one
      % of them is a scalar. Intended for elliptic (e<1) orbits; the range of
      % the result and the treatment of the revolutions are those of the C++
      % function (see include/Astro/Kepler.hxx).
      res = AstroKeplerMexWrapper( 'true_anomaly_to_mean_anomaly', theta, e );
    end
    % - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
    function res = true_anomaly_to_eccentric_anomaly( theta, e )
      % TRUE_ANOMALY_TO_ECCENTRIC_ANOMALY  Convert the true anomaly theta into the eccentric anomaly E.
      %
      %   res = AstroKepler.true_anomaly_to_eccentric_anomaly( theta, e )
      %
      % theta [rad] and the eccentricity e are arrays of the same size or one
      % of them is a scalar. Intended for elliptic (e<1) orbits; the range of
      % the result and the treatment of the revolutions are those of the C++
      % function (see include/Astro/Kepler.hxx).
      res = AstroKeplerMexWrapper( 'true_anomaly_to_eccentric_anomaly', theta, e );
    end
    % - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
    function res = eccentric_anomaly_to_mean_anomaly( E, e )
      % ECCENTRIC_ANOMALY_TO_MEAN_ANOMALY  Convert the eccentric anomaly E into the mean anomaly M.
      %
      %   res = AstroKepler.eccentric_anomaly_to_mean_anomaly( E, e )
      %
      % E [rad] and the eccentricity e are arrays of the same size or one of
      % them is a scalar. Intended for elliptic (e<1) orbits; the range of the
      % result and the treatment of the revolutions are those of the C++
      % function (see include/Astro/Kepler.hxx).
      res = AstroKeplerMexWrapper( 'eccentric_anomaly_to_mean_anomaly', E, e );
    end
    % - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
    function res = true_anomaly_to_H( theta, e )
      % TRUE_ANOMALY_TO_H  Convert the true anomaly theta into the hyperbolic anomaly H.
      %
      %   res = AstroKepler.true_anomaly_to_H( theta, e )
      %
      % theta [rad] and the eccentricity e are arrays of the same size or one
      % of them is a scalar. Intended for hyperbolic (e>1) orbits; the range of
      % the result and the treatment of the revolutions are those of the C++
      % function (see include/Astro/Kepler.hxx).
      res = AstroKeplerMexWrapper( 'true_anomaly_to_H', theta, e );
    end
    % - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
    function res = H_to_mean_anomaly( H, e )
      % H_TO_MEAN_ANOMALY  Convert the hyperbolic anomaly H into the mean anomaly M.
      %
      %   res = AstroKepler.H_to_mean_anomaly( H, e )
      %
      % H [rad] and the eccentricity e are arrays of the same size or one of
      % them is a scalar. Intended for hyperbolic (e>1) orbits; the range of
      % the result and the treatment of the revolutions are those of the C++
      % function (see include/Astro/Kepler.hxx).
      res = AstroKeplerMexWrapper( 'H_to_mean_anomaly', H, e );
    end
    % - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
    function res = mean_anomaly_to_true_anomaly( M, e )
      % MEAN_ANOMALY_TO_TRUE_ANOMALY  Convert the mean anomaly M into the true anomaly theta.
      %
      %   res = AstroKepler.mean_anomaly_to_true_anomaly( M, e )
      %
      % M [rad] and the eccentricity e are arrays of the same size or one of
      % them is a scalar. Intended for elliptic (e<1) orbits; the range of the
      % result and the treatment of the revolutions are those of the C++
      % function (see include/Astro/Kepler.hxx).
      res = AstroKeplerMexWrapper( 'mean_anomaly_to_true_anomaly', M, e );
    end
    % - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
    function res = true_longitude_to_mean_longitude( EQ, L )
      % TRUE_LONGITUDE_TO_MEAN_LONGITUDE  Mean longitude lambda from the true longitude L.
      %
      %   lambda = AstroKepler.true_longitude_to_mean_longitude( EQ, L )
      %
      % EQ is a struct with the equinoctial elements (fields p,f,g,h,k and
      % retrograde, default false); the fields can be scalars or vectors (the
      % result has one item for each element, a scalar field is repeated). L
      % [rad].
      res = AstroKeplerMexWrapper( 'true_longitude_to_mean_longitude', EQ, L );
    end
    % - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
    function res = mean_longitude_to_true_longitude( EQ, lambda )
      % MEAN_LONGITUDE_TO_TRUE_LONGITUDE  True longitude L from the mean longitude lambda.
      %
      %   L = AstroKepler.mean_longitude_to_true_longitude( EQ, lambda )
      %
      % EQ is a struct with the equinoctial elements (fields p,f,g,h,k and
      % retrograde, default false); the fields can be scalars or vectors (the
      % result has one item for each element, a scalar field is repeated).
      % lambda [rad].
      res = AstroKeplerMexWrapper( 'mean_longitude_to_true_longitude', EQ, lambda );
    end
    % - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
    function res = equinoctial_to_invariant_A( EQ )
      % EQUINOCTIAL_TO_INVARIANT_A  Equinoctial elements to the invariant A.
      %
      %   res = AstroKepler.equinoctial_to_invariant_A( EQ )
      %
      % EQ is a struct with the equinoctial elements (fields p,f,g,h,k and
      % retrograde, default false); the fields can be scalars or vectors (the
      % result has one item for each element, a scalar field is repeated).
      res = AstroKeplerMexWrapper( 'equinoctial_to_invariant_A', EQ );
    end
    % - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
    function res = equinoctial_to_invariant_E( EQ )
      % EQUINOCTIAL_TO_INVARIANT_E  Equinoctial elements to the invariant E.
      %
      %   res = AstroKepler.equinoctial_to_invariant_E( EQ )
      %
      % EQ is a struct with the equinoctial elements (fields p,f,g,h,k and
      % retrograde, default false); the fields can be scalars or vectors (the
      % result has one item for each element, a scalar field is repeated).
      res = AstroKeplerMexWrapper( 'equinoctial_to_invariant_E', EQ );
    end
    % - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
    function res = equinoctial_to_invariant_I( EQ )
      % EQUINOCTIAL_TO_INVARIANT_I  Equinoctial elements to the invariant I.
      %
      %   res = AstroKepler.equinoctial_to_invariant_I( EQ )
      %
      % EQ is a struct with the equinoctial elements (fields p,f,g,h,k and
      % retrograde, default false); the fields can be scalars or vectors (the
      % result has one item for each element, a scalar field is repeated).
      res = AstroKeplerMexWrapper( 'equinoctial_to_invariant_I', EQ );
    end
    % - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
    function res = equinoctial_to_invariant_lowercase_omega( EQ )
      % EQUINOCTIAL_TO_INVARIANT_LOWERCASE_OMEGA  Equinoctial elements to the invariant lowercase omega (argument of the periapsis).
      %
      %   res = AstroKepler.equinoctial_to_invariant_lowercase_omega( EQ )
      %
      % EQ is a struct with the equinoctial elements (fields p,f,g,h,k and
      % retrograde, default false); the fields can be scalars or vectors (the
      % result has one item for each element, a scalar field is repeated).
      res = AstroKeplerMexWrapper( 'equinoctial_to_invariant_lowercase_omega', EQ );
    end
    % - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
    function res = equinoctial_to_invariant_uppercase_Omega( EQ )
      % EQUINOCTIAL_TO_INVARIANT_UPPERCASE_OMEGA  Equinoctial elements to the invariant uppercase Omega (longitude of the node).
      %
      %   res = AstroKepler.equinoctial_to_invariant_uppercase_Omega( EQ )
      %
      % EQ is a struct with the equinoctial elements (fields p,f,g,h,k and
      % retrograde, default false); the fields can be scalars or vectors (the
      % result has one item for each element, a scalar field is repeated).
      res = AstroKeplerMexWrapper( 'equinoctial_to_invariant_uppercase_Omega', EQ );
    end
    % - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
    function res = equinoctial_to_apoapsis( EQ )
      % EQUINOCTIAL_TO_APOAPSIS  Equinoctial elements to the apoapsis distance p/(1-e).
      %
      %   res = AstroKepler.equinoctial_to_apoapsis( EQ )
      %
      % EQ is a struct with the equinoctial elements (fields p,f,g,h,k and
      % retrograde, default false); the fields can be scalars or vectors (the
      % result has one item for each element, a scalar field is repeated).
      res = AstroKeplerMexWrapper( 'equinoctial_to_apoapsis', EQ );
    end
    % - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
    function res = equinoctial_to_periapsis( EQ )
      % EQUINOCTIAL_TO_PERIAPSIS  Equinoctial elements to the periapsis distance p/(1+e).
      %
      %   res = AstroKepler.equinoctial_to_periapsis( EQ )
      %
      % EQ is a struct with the equinoctial elements (fields p,f,g,h,k and
      % retrograde, default false); the fields can be scalars or vectors (the
      % result has one item for each element, a scalar field is repeated).
      res = AstroKeplerMexWrapper( 'equinoctial_to_periapsis', EQ );
    end
    % - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
    function res = equinoctial_to_orbit_energy( EQ, muS )
      % EQUINOCTIAL_TO_ORBIT_ENERGY  Specific orbital energy -muS/(2a).
      %
      %   E = AstroKepler.equinoctial_to_orbit_energy( EQ, muS )
      %
      % EQ is a struct with the equinoctial elements (fields p,f,g,h,k and
      % retrograde, default false); the fields can be scalars or vectors (the
      % result has one item for each element, a scalar field is repeated).
      res = AstroKeplerMexWrapper( 'equinoctial_to_orbit_energy', EQ, muS );
    end
    % - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
    function res = equinoctial_to_invariant_Lvec( EQ, muS )
      % EQUINOCTIAL_TO_INVARIANT_LVEC  Invariant angular momentum vector from the equinoctial elements.
      %
      %   res = AstroKepler.equinoctial_to_invariant_Lvec( EQ, muS )
      %
      % EQ is a struct with the equinoctial elements (fields p,f,g,h,k and
      % retrograde, default false); the fields can be scalars or vectors (the
      % result has one item for each element, a scalar field is repeated). The
      % result is 3 x N.
      res = AstroKeplerMexWrapper( 'equinoctial_to_invariant_Lvec', EQ, muS );
    end
    % - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
    function res = equinoctial_to_invariant_Avec( EQ, muS )
      % EQUINOCTIAL_TO_INVARIANT_AVEC  Invariant Laplace-Runge-Lenz (eccentricity) vector from the equinoctial elements.
      %
      %   res = AstroKepler.equinoctial_to_invariant_Avec( EQ, muS )
      %
      % EQ is a struct with the equinoctial elements (fields p,f,g,h,k and
      % retrograde, default false); the fields can be scalars or vectors (the
      % result has one item for each element, a scalar field is repeated). The
      % result is 3 x N.
      res = AstroKeplerMexWrapper( 'equinoctial_to_invariant_Avec', EQ, muS );
    end
    % - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
    function EQ = invariant_to_equinoctial( L, A, muS, retrograde )
      % INVARIANT_TO_EQUINOCTIAL  Equinoctial elements from the invariant vectors.
      %
      %   EQ = AstroKepler.invariant_to_equinoctial( L, A, muS, retrograde )
      %
      % L and A are 3 x N invariant vectors (see equinoctial_to_invariant_Lvec
      % and equinoctial_to_invariant_Avec); retrograde selects the
      % representation. The result is a struct EQ.
      EQ = AstroKeplerMexWrapper( 'invariant_to_equinoctial', L, A, muS, retrograde );
    end
    % - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
    function res = eccentricity_vector( P, V, muS )
      % ECCENTRICITY_VECTOR  Eccentricity vector of the orbit through the state (P,V).
      %
      %   e = AstroKepler.eccentricity_vector( P, V, muS )
      %
      % P and V are 3 x N position and velocity; the result is 3 x N.
      res = AstroKeplerMexWrapper( 'eccentricity_vector', P, V, muS );
    end
    % - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
    function res = equinoctial_to_x( EQ, L )
      % EQUINOCTIAL_TO_X  Equinoctial elements to the x component of the position.
      %
      %   res = AstroKepler.equinoctial_to_x( EQ, L )
      %
      % EQ is a struct with the equinoctial elements (fields p,f,g,h,k and
      % retrograde, default false); the fields can be scalars or vectors (the
      % result has one item for each element, a scalar field is repeated). L is
      % the true longitude [rad].
      res = AstroKeplerMexWrapper( 'equinoctial_to_x', EQ, L );
    end
    % - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
    function res = equinoctial_to_y( EQ, L )
      % EQUINOCTIAL_TO_Y  Equinoctial elements to the y component of the position.
      %
      %   res = AstroKepler.equinoctial_to_y( EQ, L )
      %
      % EQ is a struct with the equinoctial elements (fields p,f,g,h,k and
      % retrograde, default false); the fields can be scalars or vectors (the
      % result has one item for each element, a scalar field is repeated). L is
      % the true longitude [rad].
      res = AstroKeplerMexWrapper( 'equinoctial_to_y', EQ, L );
    end
    % - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
    function res = equinoctial_to_z( EQ, L )
      % EQUINOCTIAL_TO_Z  Equinoctial elements to the z component of the position.
      %
      %   res = AstroKepler.equinoctial_to_z( EQ, L )
      %
      % EQ is a struct with the equinoctial elements (fields p,f,g,h,k and
      % retrograde, default false); the fields can be scalars or vectors (the
      % result has one item for each element, a scalar field is repeated). L is
      % the true longitude [rad].
      res = AstroKeplerMexWrapper( 'equinoctial_to_z', EQ, L );
    end
    % - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
    function res = equinoctial_to_vx( EQ, L, muS )
      % EQUINOCTIAL_TO_VX  Equinoctial elements to the x component of the velocity.
      %
      %   res = AstroKepler.equinoctial_to_vx( EQ, L, muS )
      %
      % EQ is a struct with the equinoctial elements (fields p,f,g,h,k and
      % retrograde, default false); the fields can be scalars or vectors (the
      % result has one item for each element, a scalar field is repeated). L is
      % the true longitude [rad]. muS is the gravitational parameter.
      res = AstroKeplerMexWrapper( 'equinoctial_to_vx', EQ, L, muS );
    end
    % - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
    function res = equinoctial_to_vy( EQ, L, muS )
      % EQUINOCTIAL_TO_VY  Equinoctial elements to the y component of the velocity.
      %
      %   res = AstroKepler.equinoctial_to_vy( EQ, L, muS )
      %
      % EQ is a struct with the equinoctial elements (fields p,f,g,h,k and
      % retrograde, default false); the fields can be scalars or vectors (the
      % result has one item for each element, a scalar field is repeated). L is
      % the true longitude [rad]. muS is the gravitational parameter.
      res = AstroKeplerMexWrapper( 'equinoctial_to_vy', EQ, L, muS );
    end
    % - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
    function res = equinoctial_to_vz( EQ, L, muS )
      % EQUINOCTIAL_TO_VZ  Equinoctial elements to the z component of the velocity.
      %
      %   res = AstroKepler.equinoctial_to_vz( EQ, L, muS )
      %
      % EQ is a struct with the equinoctial elements (fields p,f,g,h,k and
      % retrograde, default false); the fields can be scalars or vectors (the
      % result has one item for each element, a scalar field is repeated). L is
      % the true longitude [rad]. muS is the gravitational parameter.
      res = AstroKeplerMexWrapper( 'equinoctial_to_vz', EQ, L, muS );
    end
    % - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
    function res = equinoctial_to_radius( EQ, L )
      % EQUINOCTIAL_TO_RADIUS  Equinoctial elements to the distance from the attractor.
      %
      %   res = AstroKepler.equinoctial_to_radius( EQ, L )
      %
      % EQ is a struct with the equinoctial elements (fields p,f,g,h,k and
      % retrograde, default false); the fields can be scalars or vectors (the
      % result has one item for each element, a scalar field is repeated). L is
      % the true longitude [rad].
      res = AstroKeplerMexWrapper( 'equinoctial_to_radius', EQ, L );
    end
    % - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
    function res = equinoctial_to_speed( EQ, L, muS )
      % EQUINOCTIAL_TO_SPEED  Equinoctial elements to the speed |v|.
      %
      %   res = AstroKepler.equinoctial_to_speed( EQ, L, muS )
      %
      % EQ is a struct with the equinoctial elements (fields p,f,g,h,k and
      % retrograde, default false); the fields can be scalars or vectors (the
      % result has one item for each element, a scalar field is repeated). L is
      % the true longitude [rad]. muS is the gravitational parameter.
      res = AstroKeplerMexWrapper( 'equinoctial_to_speed', EQ, L, muS );
    end
    % - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
    function P = equinoctial_to_point( EQ, L )
      % EQUINOCTIAL_TO_POINT  Position from the equinoctial elements and the true longitude.
      %
      %   P = AstroKepler.equinoctial_to_point( EQ, L )
      %
      % EQ is a struct with the equinoctial elements (fields p,f,g,h,k and
      % retrograde, default false); the fields can be scalars or vectors (the
      % result has one item for each element, a scalar field is repeated). The
      % result is 3 x N.
      P = AstroKeplerMexWrapper( 'equinoctial_to_point', EQ, L );
    end
    % - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
    function V = equinoctial_to_velocity( EQ, L, muS )
      % EQUINOCTIAL_TO_VELOCITY  Velocity vector from the equinoctial elements.
      %
      %   V = AstroKepler.equinoctial_to_velocity( EQ, L, muS )
      %
      % EQ is a struct with the equinoctial elements (fields p,f,g,h,k and
      % retrograde, default false); the fields can be scalars or vectors (the
      % result has one item for each element, a scalar field is repeated). The
      % result is 3 x N (use equinoctial_to_speed for |v|).
      V = AstroKeplerMexWrapper( 'equinoctial_to_velocity', EQ, L, muS );
    end
    % - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
    function [P,V] = equinoctial_to_point_and_velocity( EQ, L, muS )
      % EQUINOCTIAL_TO_POINT_AND_VELOCITY  Position and velocity from the equinoctial elements.
      %
      %   [P,V] = AstroKepler.equinoctial_to_point_and_velocity( EQ, L, muS )
      %
      % EQ is a struct with the equinoctial elements (fields p,f,g,h,k and
      % retrograde, default false); the fields can be scalars or vectors (the
      % result has one item for each element, a scalar field is repeated). P
      % and V are 3 x N.
      [P,V] = AstroKeplerMexWrapper( 'equinoctial_to_point_and_velocity', EQ, L, muS );
    end
    % - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
    function [EQ,L,K,theta,M0] = point_and_velocity_to_Equinoctial_and_Keplerian( P, V, muS )
      % POINT_AND_VELOCITY_TO_EQUINOCTIAL_AND_KEPLERIAN  Equinoctial and Keplerian elements from the Cartesian state.
      %
      %   [EQ,L,K,theta,M0] = AstroKepler.point_and_velocity_to_Equinoctial_and_Keplerian( P, V, muS )
      %
      % P and V are 3 x N position and velocity. EQ and K are structs, L is the
      % true longitude, theta the true anomaly and M0 the mean anomaly [rad].
      % Circular and equatorial orbits are handled without singularities.
      [EQ,L,K,theta,M0] = AstroKeplerMexWrapper( 'point_and_velocity_to_Equinoctial_and_Keplerian', P, V, muS );
    end
    % - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
    function [P,V] = Keplerian_to_point_and_velocity( K, theta, muS )
      % KEPLERIAN_TO_POINT_AND_VELOCITY  Cartesian state from the Keplerian elements and the true anomaly.
      %
      %   [P,V] = AstroKepler.Keplerian_to_point_and_velocity( K, theta, muS )
      %
      % K is a struct with the Keplerian elements (fields a,e,i,Omega,omega);
      % the fields can be scalars or vectors (a scalar field is repeated).
      % theta is the true anomaly [rad].
      [P,V] = AstroKeplerMexWrapper( 'Keplerian_to_point_and_velocity', K, theta, muS );
    end
    % - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
    function varargout = from_Keplerian_to_Equinoctial( K, varargin )
      % FROM_KEPLERIAN_TO_EQUINOCTIAL  Keplerian elements to equinoctial elements.
      %
      %   EQ = AstroKepler.from_Keplerian_to_Equinoctial( K )
      %   [EQ,L] = AstroKepler.from_Keplerian_to_Equinoctial( K, theta )
      %
      % K is a struct with the Keplerian elements (fields a,e,i,Omega,omega);
      % the fields can be scalars or vectors (a scalar field is repeated). With
      % theta (true anomaly [rad]) the true longitude L is also returned.
      [varargout{1:max(nargout,1)}] = AstroKeplerMexWrapper( 'from_Keplerian_to_Equinoctial', K, varargin{:} );
    end
    % - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
    function varargout = from_equinoctial_to_Keplerian( EQ, varargin )
      % FROM_EQUINOCTIAL_TO_KEPLERIAN  Equinoctial elements to Keplerian elements.
      %
      %   K = AstroKepler.from_equinoctial_to_Keplerian( EQ )
      %   [K,theta] = AstroKepler.from_equinoctial_to_Keplerian( EQ, L )
      %
      % EQ is a struct with the equinoctial elements (fields p,f,g,h,k and
      % retrograde, default false); the fields can be scalars or vectors (the
      % result has one item for each element, a scalar field is repeated). With
      % L (true longitude [rad]) the true anomaly theta is also returned.
      [varargout{1:max(nargout,1)}] = AstroKeplerMexWrapper( 'from_equinoctial_to_Keplerian', EQ, varargin{:} );
    end
    % - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
    function [f,g,w] = equinoctial_to_reference( EQ )
      % EQUINOCTIAL_TO_REFERENCE  Unit vectors (f,g,w) of the equinoctial reference frame.
      %
      %   [f,g,w] = AstroKepler.equinoctial_to_reference( EQ )
      %
      % EQ is a struct with the equinoctial elements (fields p,f,g,h,k and
      % retrograde, default false); the fields can be scalars or vectors (the
      % result has one item for each element, a scalar field is repeated). f,
      % g, w are 3 x N, expressed in the inertial frame.
      [f,g,w] = AstroKeplerMexWrapper( 'equinoctial_to_reference', EQ );
    end
    % - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
    function [X,Y,Z] = Keplerian_to_reference( K )
      % KEPLERIAN_TO_REFERENCE  Unit vectors (X,Y,Z) of the orbital reference frame.
      %
      %   [X,Y,Z] = AstroKepler.Keplerian_to_reference( K )
      %
      % K is a struct with the Keplerian elements (fields a,e,i,Omega,omega);
      % the fields can be scalars or vectors (a scalar field is repeated). X
      % (towards the periapsis), Y and Z (normal) are 3 x N.
      [X,Y,Z] = AstroKeplerMexWrapper( 'Keplerian_to_reference', K );
    end
    % - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
    function [Dr,Dt,Dn] = point_and_velocity_to_Frenet_RTN( P, V )
      % POINT_AND_VELOCITY_TO_FRENET_RTN  Radial, transversal and normal unit vectors from the state.
      %
      %   [Dr,Dt,Dn] = AstroKepler.point_and_velocity_to_Frenet_RTN( P, V )
      %
      % P and V are 3 x N; Dr, Dt, Dn are 3 x N.
      [Dr,Dt,Dn] = AstroKeplerMexWrapper( 'point_and_velocity_to_Frenet_RTN', P, V );
    end
    % - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
    function [Dr,Dt,Dn] = equinoctial_to_Frenet_RTN( EQ, L )
      % EQUINOCTIAL_TO_FRENET_RTN  Radial, transversal and normal unit vectors from the elements.
      %
      %   [Dr,Dt,Dn] = AstroKepler.equinoctial_to_Frenet_RTN( EQ, L )
      %
      % EQ is a struct with the equinoctial elements (fields p,f,g,h,k and
      % retrograde, default false); the fields can be scalars or vectors (the
      % result has one item for each element, a scalar field is repeated). Dr,
      % Dt, Dn are 3 x N.
      [Dr,Dt,Dn] = AstroKeplerMexWrapper( 'equinoctial_to_Frenet_RTN', EQ, L );
    end
    % - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
    function R = equinoctial_to_RTN_matrix( EQ, L )
      % EQUINOCTIAL_TO_RTN_MATRIX  Rotation matrix whose columns are Dr, Dt, Dn.
      %
      %   R = AstroKepler.equinoctial_to_RTN_matrix( EQ, L )
      %
      % EQ is a struct with the equinoctial elements (fields p,f,g,h,k and
      % retrograde, default false); the fields can be scalars or vectors (the
      % result has one item for each element, a scalar field is repeated). R is
      % 3 x 3 (3 x 3 x N for N > 1); the rows are the unit vectors (radial,
      % transversal, normal) in the inertial frame: Trtn = R*Txyz, Txyz =
      % R'*Trtn.
      R = AstroKeplerMexWrapper( 'equinoctial_to_RTN_matrix', EQ, L );
    end
    % - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
    function Txyz = equinoctial_Trtn_to_Txyz( EQ, L, Trtn )
      % EQUINOCTIAL_TRTN_TO_TXYZ  Transform a vector from RTN components to inertial components (orbit given by EQ,L).
      %
      %   Txyz = AstroKepler.equinoctial_Trtn_to_Txyz( EQ, L, Trtn )
      %
      % EQ is a struct with the equinoctial elements (fields p,f,g,h,k and
      % retrograde, default false); the fields can be scalars or vectors (the
      % result has one item for each element, a scalar field is repeated). Trtn
      % is 3 x N, the result is 3 x N.
      Txyz = AstroKeplerMexWrapper( 'equinoctial_Trtn_to_Txyz', EQ, L, Trtn );
    end
    % - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
    function Trtn = equinoctial_Txyz_to_Trtn( EQ, L, Txyz )
      % EQUINOCTIAL_TXYZ_TO_TRTN  Transform a vector from inertial components to RTN components (orbit given by EQ,L).
      %
      %   Trtn = AstroKepler.equinoctial_Txyz_to_Trtn( EQ, L, Txyz )
      %
      % EQ is a struct with the equinoctial elements (fields p,f,g,h,k and
      % retrograde, default false); the fields can be scalars or vectors (the
      % result has one item for each element, a scalar field is repeated). Txyz
      % is 3 x N, the result is 3 x N.
      Trtn = AstroKeplerMexWrapper( 'equinoctial_Txyz_to_Trtn', EQ, L, Txyz );
    end
    % - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
    function Txyz = point_and_velocity_Trtn_to_Txyz( P, V, Trtn )
      % POINT_AND_VELOCITY_TRTN_TO_TXYZ  Transform a vector from RTN components to inertial components (state P,V).
      %
      %   Txyz = AstroKepler.point_and_velocity_Trtn_to_Txyz( P, V, Trtn )
      %
      % P, V and Trtn are 3 x N, the result is 3 x N.
      Txyz = AstroKeplerMexWrapper( 'point_and_velocity_Trtn_to_Txyz', P, V, Trtn );
    end
    % - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
    function Trtn = point_and_velocity_Txyz_to_Trtn( P, V, Txyz )
      % POINT_AND_VELOCITY_TXYZ_TO_TRTN  Transform a vector from inertial components to RTN components (state P,V).
      %
      %   Trtn = AstroKepler.point_and_velocity_Txyz_to_Trtn( P, V, Txyz )
      %
      % P, V and Txyz are 3 x N, the result is 3 x N.
      Trtn = AstroKeplerMexWrapper( 'point_and_velocity_Txyz_to_Trtn', P, V, Txyz );
    end
    % - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
    function [A,b] = equinoctial_matrix( EQ, L, muS )
      % EQUINOCTIAL_MATRIX  Matrix of the Gauss variational equations in equinoctial elements.
      %
      %   [A,b] = AstroKepler.equinoctial_matrix( EQ, L, muS )
      %
      % EQ is a struct with the equinoctial elements (fields p,f,g,h,k and
      % retrograde, default false); the fields can be scalars or vectors (the
      % result has one item for each element, a scalar field is repeated). A is
      % 6 x 3 (6 x 3 x N for N > 1): d(p,f,g,h,k,L)/dt = A*Trtn + [0;0;0;0;0;b]
      % where Trtn is the acceleration in the RTN frame.
      [A,b] = AstroKeplerMexWrapper( 'equinoctial_matrix', EQ, L, muS );
    end
    % - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
    function ok = equinoctial_sanity_check( EQ )
      % EQUINOCTIAL_SANITY_CHECK  True if the equinoctial elements are finite and admissible.
      %
      %   ok = AstroKepler.equinoctial_sanity_check( EQ )
      %
      % Checks p>0, f^2+g^2<1 and that all the elements are finite. EQ is a
      % struct with the equinoctial elements (fields p,f,g,h,k and retrograde,
      % default false); the fields can be scalars or vectors (the result has
      % one item for each element, a scalar field is repeated).
      ok = AstroKeplerMexWrapper( 'equinoctial_sanity_check', EQ );
    end
    % - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
    function res = equinoctial_is_singular( EQ, varargin )
      % EQUINOCTIAL_IS_SINGULAR  True if the equinoctial representation is (nearly) singular.
      %
      %   res = AstroKepler.equinoctial_is_singular( EQ [, tol_i] )
      %
      % EQ is a struct with the equinoctial elements (fields p,f,g,h,k and
      % retrograde, default false); the fields can be scalars or vectors (the
      % result has one item for each element, a scalar field is repeated).
      % tol_i is the tolerance on the inclination (default 1e-8).
      res = AstroKeplerMexWrapper( 'equinoctial_is_singular', EQ, varargin{:} );
    end
    % - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
    function ok = keplerian_sanity_check( K, varargin )
      % KEPLERIAN_SANITY_CHECK  True if the Keplerian elements are finite and admissible.
      %
      %   ok = AstroKepler.keplerian_sanity_check( K [, allow_hyperbolic] )
      %
      % K is a struct with the Keplerian elements (fields a,e,i,Omega,omega);
      % the fields can be scalars or vectors (a scalar field is repeated). With
      % allow_hyperbolic = true the hyperbolic orbits (a<0, e>1) are accepted.
      ok = AstroKeplerMexWrapper( 'keplerian_sanity_check', K, varargin{:} );
    end
    % - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
    function res = keplerian_is_singular( K, varargin )
      % KEPLERIAN_IS_SINGULAR  True if the Keplerian elements are (nearly) singular.
      %
      %   res = AstroKepler.keplerian_is_singular( K [, tol_i [, tol_e]] )
      %
      % K is a struct with the Keplerian elements (fields a,e,i,Omega,omega);
      % the fields can be scalars or vectors (a scalar field is repeated).
      % Singular: sin(i), e or e-1 smaller than the tolerances (default 1e-8).
      res = AstroKeplerMexWrapper( 'keplerian_is_singular', K, varargin{:} );
    end
    % - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
    function txt = equinoctial_info( EQ )
      % EQUINOCTIAL_INFO  Text describing the equinoctial elements.
      %
      %   txt = AstroKepler.equinoctial_info( EQ )
      %
      % EQ must contain a single set of elements.
      txt = AstroKeplerMexWrapper( 'equinoctial_info', EQ );
    end
    % - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
    function txt = keplerian_info( K )
      % KEPLERIAN_INFO  Text describing the Keplerian elements.
      %
      %   txt = AstroKepler.keplerian_info( K )
      %
      % K must contain a single set of elements; the angles are printed in
      % radians and degrees.
      txt = AstroKeplerMexWrapper( 'keplerian_info', K );
    end

  end

end

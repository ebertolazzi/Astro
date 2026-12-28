% ASTRO  Unperturbed (Keplerian) orbit of a body around an attractor.
%
%   A = Astro()                 empty object, then call a setup method
%   A = Astro( name )           empty object with the given name
%   A = Astro( S )              object defined by the struct S (see setup)
%
% Class wrapper (handle class) of the C++ class AstroLib::Astro. The orbit of
% a planet, an asteroid or a spacecraft around an attractor of gravitational
% parameter muS is elliptic (e<=1) or hyperbolic (e>1, a<0). It is stored with
% the modified equinoctial elements (p,f,g,h,k with the retrograde flag), with
% the classical Keplerian ones (a,e,i,Omega,omega) and with the epoch t0 and the
% position on the orbit at the epoch (mean anomaly M0, true anomaly theta0, true
% longitude L0). The motion is
%
%   M(t) = M0 + Mdot (t-t0),   Mdot = sqrt(muS) |a|^(-3/2),
%   L(t) = theta(t) + omega + I*Omega,   I = +1 (prograde), -1 (retrograde).
%
% Units: lengths, times and muS must be consistent (e.g. AU, days and
% AstroUnits.muSun_UA3DAY2); angles are in radians. Positions, velocities,
% accelerations and jerks are the components in the inertial frame xyz of the
% elements. Array arguments (times, longitudes, anomalies) are evaluated
% element by element and the vectors are returned as 3 x N matrices.
%
% Example
%
%   A = Astro( 'Earth' );
%   A.setup_Keplerian( 'Earth', 54000, 1.00000261, 0.01671123, 0, ...
%                      1.796, 0, 0.1, AstroUnits.muSun_UA3DAY2 );
%   t = 54000 + (0:10:360);
%   P = A.position( t );          % 3 x 37
%   disp( A.period );
%
% See also AstroKepler, AstroDynamics, AstroTransfer, AstroUnits.
%

% Part of the MATLAB toolbox of Astro (https://github.com/ebertolazzi/Astro)
% Copyright (c) Enrico Bertolazzi 2016-2026. All rights reserved.
% See the file license.txt for more details.

classdef Astro < handle

  properties (SetAccess = private, Hidden = true)
    % handle of the underlying C++ object
    objectHandle;
    call_delete;
  end

  methods

    % - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
    function self = Astro( varargin )
      % ASTRO  Create an (empty) orbit object.
      %
      %   A = Astro()
      %   A = Astro( name )
      %   A = Astro( S )
      %
      % name is the name of the body; S is a struct accepted by setup(S).
      self.call_delete = false;
      if nargin == 0
        self.objectHandle = AstroMexWrapper( 'new' );
      elseif nargin == 1 && isstruct( varargin{1} )
        self.objectHandle = AstroMexWrapper( 'new' );
        self.call_delete  = true;
        self.setup( varargin{1} );
      elseif nargin == 1
        self.objectHandle = AstroMexWrapper( 'new', varargin{1} );
      else
        error( 'Astro:constructor', 'Astro expects 0 or 1 argument' );
      end
      self.call_delete = true;
    end

    % - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
    function delete( self )
      % DELETE  Destroy the underlying C++ object.
      if self.call_delete
        AstroMexWrapper( 'delete', self.objectHandle );
      end
      self.call_delete  = false;
      self.objectHandle = 0;
    end

    % - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
    function obj = copy( self )
      % COPY  Independent copy of the orbit object.
      %
      %   B = A.copy()
      obj = Astro();
      AstroMexWrapper( 'delete', obj.objectHandle );
      obj.objectHandle = AstroMexWrapper( 'copy', self.objectHandle );
    end

    % - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
    function h = obj_handle( self )
      % OBJ_HANDLE  Handle of the C++ object (2x1 uint64), for the MEX functions.
      %
      %   h = A.obj_handle()
      h = self.objectHandle;
    end

    % - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
    function res = name( self )
      % NAME  Name of the body.
      %
      %   res = A.name()
      res = AstroMexWrapper( 'name', self.objectHandle );
    end
    % - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
    function txt = info( self )
      % INFO  Text with the orbital elements (equinoctial and Keplerian).
      %
      %   txt = A.info()
      %
      % Multi-line text with name, retrograde/normal mode, t0, Mdot, M0, L(t0),
      % muS, period and both sets of elements (the angles of the Keplerian set
      % are in degrees).
      txt = AstroMexWrapper( 'info', self.objectHandle );
    end
    % - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
    function print_info( self )
      % PRINT_INFO  Print info() on the command window.
      %
      %   A.print_info()
      fprintf( '%s', AstroMexWrapper( 'info', self.objectHandle ) );
    end
    % - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
    function ok = check_for_consistency( self )
      % CHECK_FOR_CONSISTENCY  True if the equinoctial elements and L0 are consistent.
      %
      %   ok = A.check_for_consistency()
      %
      % See AstroTransfer.check_EQ_for_consistency.
      ok = AstroMexWrapper( 'check_for_consistency', self.objectHandle );
    end
    % - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
    function setup_Keplerian( self, varargin )
      % SETUP_KEPLERIAN  Define the orbit from the Keplerian elements.
      %
      %   A.setup_Keplerian( name, t0, a, e, Omega, omega, i, M0, muS )
      %   A.setup_Keplerian( S )
      %
      % name: name of the body; t0: epoch; a: semi-major axis (negative for
      % hyperbolic orbits); e: eccentricity; Omega: longitude of the ascending
      % node [rad] (NB: before omega); omega: argument of the periapsis [rad];
      % i: inclination [rad]; M0: mean anomaly at t0 [rad]; muS: gravitational
      % parameter of the attractor. S is a struct with the same names as fields
      % (name is optional). Times and muS must be in consistent units, e.g.
      % days and AstroUnits.muSun_UA3DAY2.
      AstroMexWrapper( 'setup_Keplerian', self.objectHandle, varargin{:} );
    end
    % - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
    function setup_Equinoctial( self, varargin )
      % SETUP_EQUINOCTIAL  Define the orbit from the modified equinoctial elements.
      %
      %   A.setup_Equinoctial( name, t0, p, f, g, h, k, retrograde, L0, muS )
      %   A.setup_Equinoctial( S )
      %
      % p: semi-latus rectum; f = e cos(omega+I Omega), g = e sin(omega+I
      % Omega); h = tan^I(i/2) cos(Omega), k = tan^I(i/2) sin(Omega) with I =
      % +1 (prograde) or -1 (retrograde); retrograde: logical flag of the
      % representation; L0: true longitude at t0 [rad]; muS: gravitational
      % parameter. S is a struct with the same names as fields (name is
      % optional, retrograde defaults to false and the true longitude at t0 is
      % the field L or L0).
      AstroMexWrapper( 'setup_Equinoctial', self.objectHandle, varargin{:} );
    end
    % - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
    function setup( self, S )
      % SETUP  Define the orbit from a struct (Keplerian or equinoctial).
      %
      %   A.setup( S )
      %
      % S is a struct: if it has the field i it is read as setup_Keplerian(S),
      % otherwise as setup_Equinoctial(S).
      AstroMexWrapper( 'setup', self.objectHandle, S );
    end
    % - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
    function setup_using_point_and_velocity( self, varargin )
      % SETUP_USING_POINT_AND_VELOCITY  Define the orbit from the Cartesian state at the epoch.
      %
      %   A.setup_using_point_and_velocity( P, V, muS, t0 )
      %   A.setup_using_point_and_velocity( name, P, V, muS, t0 )
      %
      % P, V: position and velocity (3-vectors) at time t0 in the inertial
      % frame; muS: gravitational parameter; t0: epoch. Circular and equatorial
      % orbits are handled without singularities.
      AstroMexWrapper( 'setup_using_point_and_velocity', self.objectHandle, varargin{:} );
    end
    % - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
    function setup_PV( self, name, P, V, t0, muS )
      % SETUP_PV  Same as setup_using_point_and_velocity (argument order name,P,V,t0,muS).
      %
      %   A.setup_PV( name, P, V, t0, muS )
      %
      % Kept for compatibility with the previous versions of the toolbox.
      AstroMexWrapper( 'setup_using_point_and_velocity', self.objectHandle, name, P, V, muS, t0 );
    end
    % - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
    function make_retrograde( self )
      % MAKE_RETROGRADE  Switch to the retrograde equinoctial representation.
      %
      %   A.make_retrograde()
      %
      % The orbit does not change, only the representation (the equinoctial
      % elements h,k) does.
      AstroMexWrapper( 'make_retrograde', self.objectHandle );
    end
    % - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
    function make_not_retrograde( self )
      % MAKE_NOT_RETROGRADE  Switch to the normal (prograde) equinoctial representation.
      %
      %   A.make_not_retrograde()
      AstroMexWrapper( 'make_not_retrograde', self.objectHandle );
    end
    % - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
    function EQ = get_EQ( self )
      % GET_EQ  Equinoctial elements as a struct.
      %
      %   EQ = A.get_EQ()
      %
      % Fields p, f, g, h, k, retrograde.
      EQ = AstroMexWrapper( 'get_EQ', self.objectHandle );
    end
    % - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
    function K = get_K( self )
      % GET_K  Keplerian elements as a struct.
      %
      %   K = A.get_K()
      %
      % Fields a, e, i, Omega, omega.
      K = AstroMexWrapper( 'get_K', self.objectHandle );
    end
    % - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
    function [e,a,i,Omega,omega] = get_Keplerian_orbital( self )
      % GET_KEPLERIAN_ORBITAL  Keplerian elements e,a,i,Omega,omega.
      %
      %   [e,a,i,Omega,omega] = A.get_Keplerian_orbital()
      %
      % NB: the order is the one of the C++ function.
      [e,a,i,Omega,omega] = AstroMexWrapper( 'get_Keplerian_orbital', self.objectHandle );
    end
    % - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
    function [p,f,g,h,k] = get_Equinoctial_orbital( self )
      % GET_EQUINOCTIAL_ORBITAL  Equinoctial elements p,f,g,h,k.
      %
      %   [p,f,g,h,k] = A.get_Equinoctial_orbital()
      [p,f,g,h,k] = AstroMexWrapper( 'get_Equinoctial_orbital', self.objectHandle );
    end
    % - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
    function res = p_orbital( self )
      % P_ORBITAL  Semi-latus rectum p = a (1-e^2).
      %
      %   res = A.p_orbital()
      res = AstroMexWrapper( 'p_orbital', self.objectHandle );
    end
    % - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
    function res = f_orbital( self )
      % F_ORBITAL  Equinoctial element f = e cos(omega+I Omega).
      %
      %   res = A.f_orbital()
      res = AstroMexWrapper( 'f_orbital', self.objectHandle );
    end
    % - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
    function res = g_orbital( self )
      % G_ORBITAL  Equinoctial element g = e sin(omega+I Omega).
      %
      %   res = A.g_orbital()
      res = AstroMexWrapper( 'g_orbital', self.objectHandle );
    end
    % - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
    function res = h_orbital( self )
      % H_ORBITAL  Equinoctial element h = tan^I(i/2) cos(Omega).
      %
      %   res = A.h_orbital()
      res = AstroMexWrapper( 'h_orbital', self.objectHandle );
    end
    % - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
    function res = k_orbital( self )
      % K_ORBITAL  Equinoctial element k = tan^I(i/2) sin(Omega).
      %
      %   res = A.k_orbital()
      res = AstroMexWrapper( 'k_orbital', self.objectHandle );
    end
    % - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
    function res = retrograde( self )
      % RETROGRADE  True if the equinoctial representation is the retrograde one.
      %
      %   res = A.retrograde()
      res = AstroMexWrapper( 'retrograde', self.objectHandle );
    end
    % - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
    function res = a_orbital( self )
      % A_ORBITAL  Semi-major axis (negative for hyperbolic orbits).
      %
      %   res = A.a_orbital()
      res = AstroMexWrapper( 'a_orbital', self.objectHandle );
    end
    % - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
    function res = e_orbital( self )
      % E_ORBITAL  Eccentricity.
      %
      %   res = A.e_orbital()
      res = AstroMexWrapper( 'e_orbital', self.objectHandle );
    end
    % - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
    function res = i_orbital( self )
      % I_ORBITAL  Inclination [rad].
      %
      %   res = A.i_orbital()
      res = AstroMexWrapper( 'i_orbital', self.objectHandle );
    end
    % - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
    function res = Omega_orbital( self )
      % OMEGA_ORBITAL  Longitude of the ascending node [rad].
      %
      %   res = A.Omega_orbital()
      res = AstroMexWrapper( 'Omega_orbital', self.objectHandle );
    end
    % - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
    function res = omega_orbital( self )
      % OMEGA_ORBITAL  Argument of the periapsis [rad].
      %
      %   res = A.omega_orbital()
      res = AstroMexWrapper( 'omega_orbital', self.objectHandle );
    end
    % - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
    function res = t0_orbital( self )
      % T0_ORBITAL  Epoch.
      %
      %   res = A.t0_orbital()
      res = AstroMexWrapper( 't0_orbital', self.objectHandle );
    end
    % - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
    function res = M0_orbital( self )
      % M0_ORBITAL  Mean anomaly at the epoch [rad].
      %
      %   res = A.M0_orbital()
      res = AstroMexWrapper( 'M0_orbital', self.objectHandle );
    end
    % - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
    function res = L0_orbital( self )
      % L0_ORBITAL  True longitude at the epoch [rad].
      %
      %   res = A.L0_orbital()
      res = AstroMexWrapper( 'L0_orbital', self.objectHandle );
    end
    % - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
    function res = theta0_orbital( self )
      % THETA0_ORBITAL  True anomaly at the epoch [rad].
      %
      %   res = A.theta0_orbital()
      res = AstroMexWrapper( 'theta0_orbital', self.objectHandle );
    end
    % - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
    function res = get_muS( self )
      % GET_MUS  Gravitational parameter of the attractor.
      %
      %   res = A.get_muS()
      res = AstroMexWrapper( 'get_muS', self.objectHandle );
    end
    % - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
    function res = muS( self )
      % MUS  Gravitational parameter of the attractor (same as get_muS).
      %
      %   res = A.muS()
      res = AstroMexWrapper( 'get_muS', self.objectHandle );
    end
    % - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
    function res = M0( self )
      % M0  Mean anomaly at the epoch (same as M0_orbital).
      %
      %   res = A.M0()
      res = AstroMexWrapper( 'M0_orbital', self.objectHandle );
    end
    % - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
    function res = theta0( self )
      % THETA0  True anomaly at the epoch (same as theta0_orbital).
      %
      %   res = A.theta0()
      res = AstroMexWrapper( 'theta0_orbital', self.objectHandle );
    end
    % - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
    function res = period( self )
      % PERIOD  Period of the orbit 2*pi/Mdot.
      %
      %   res = A.period()
      %
      % Mdot = sqrt(muS) |a|^(-3/2) is the mean motion.
      res = AstroMexWrapper( 'period', self.objectHandle );
    end
    % - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
    function res = apoapsis( self )
      % APOAPSIS  Apoapsis distance a (1+e).
      %
      %   res = A.apoapsis()
      res = AstroMexWrapper( 'apoapsis', self.objectHandle );
    end
    % - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
    function res = periapsis( self )
      % PERIAPSIS  Periapsis distance a (1-e).
      %
      %   res = A.periapsis()
      res = AstroMexWrapper( 'periapsis', self.objectHandle );
    end
    % - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
    function res = orbit_energy( self )
      % ORBIT_ENERGY  Specific orbital energy -muS/(2a).
      %
      %   res = A.orbit_energy()
      res = AstroMexWrapper( 'orbit_energy', self.objectHandle );
    end
    % - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
    function res = latitude_of_periapsis( self )
      % LATITUDE_OF_PERIAPSIS  Longitude of the periapsis omega+Omega reduced to [0,2*pi] [rad].
      %
      %   res = A.latitude_of_periapsis()
      res = AstroMexWrapper( 'latitude_of_periapsis', self.objectHandle );
    end
    % - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
    function res = latitude_of_apoapsis( self )
      % LATITUDE_OF_APOAPSIS  Longitude of the apoapsis omega+Omega+pi reduced to [0,2*pi] [rad].
      %
      %   res = A.latitude_of_apoapsis()
      res = AstroMexWrapper( 'latitude_of_apoapsis', self.objectHandle );
    end
    % - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
    function res = E0_angle( self )
      % E0_ANGLE  Eccentric anomaly E at the epoch [rad] (elliptic orbits).
      %
      %   res = A.E0_angle()
      res = AstroMexWrapper( 'E0_angle', self.objectHandle );
    end
    % - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
    function res = H0_angle( self )
      % H0_ANGLE  Hyperbolic anomaly H at the epoch [rad] (hyperbolic orbits).
      %
      %   res = A.H0_angle()
      res = AstroMexWrapper( 'H0_angle', self.objectHandle );
    end
    % - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
    function res = mean_anomaly( self, t )
      % MEAN_ANOMALY  Mean anomaly M(t) = M0 + Mdot (t-t0) [rad].
      %
      %   res = A.mean_anomaly( t )
      %
      % Not reduced to [0,2*pi). t is an array of times, the result has the
      % same shape.
      res = AstroMexWrapper( 'mean_anomaly', self.objectHandle, t );
    end
    % - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
    function res = true_anomaly( self, t )
      % TRUE_ANOMALY  True anomaly theta(t) [rad].
      %
      %   res = A.true_anomaly( t )
      %
      % Computed from the eccentric (or hyperbolic) anomaly. t is an array of
      % times, the result has the same shape.
      res = AstroMexWrapper( 'true_anomaly', self.objectHandle, t );
    end
    % - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
    function res = L_orbital( self, varargin )
      % L_ORBITAL  True longitude L(t) [rad].
      %
      %   res = A.L_orbital( t )
      %   res = A.L_orbital( t0, dt )
      %
      % L(t) = theta(t)+omega+I*Omega. With one argument it is periodic in t
      % for elliptic orbits. With two arguments it is the true longitude at
      % t0+dt with the revolutions counted starting from t0 (continuous in dt;
      % NB: t0 is not the epoch of the orbit).
      if nargin == 2
        res = AstroMexWrapper( 'L_orbital', self.objectHandle, varargin{1} );
      elseif nargin == 3
        res = AstroMexWrapper( 'L_orbital2', self.objectHandle, varargin{1}, varargin{2} );
      else
        error( 'Astro:L_orbital', 'L_orbital expects 1 or 2 arguments' );
      end
    end
    % - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
    function res = L_orbital_D( self, t )
      % L_ORBITAL_D  First time derivative of the true longitude [rad/time].
      %
      %   res = A.L_orbital_D( t )
      %
      % t is an array of times, the result has the same shape.
      res = AstroMexWrapper( 'L_orbital_D', self.objectHandle, t );
    end
    % - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
    function res = L_orbital_DD( self, t )
      % L_ORBITAL_DD  Second time derivative of the true longitude.
      %
      %   res = A.L_orbital_DD( t )
      %
      % t is an array of times, the result has the same shape.
      res = AstroMexWrapper( 'L_orbital_DD', self.objectHandle, t );
    end
    % - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
    function res = number_of_revolution( self, t )
      % NUMBER_OF_REVOLUTION  Number of complete revolutions floor(M(t)/(2 pi)).
      %
      %   res = A.number_of_revolution( t )
      %
      % Can be negative. t is an array of times, the result has the same shape.
      res = AstroMexWrapper( 'number_of_revolution', self.objectHandle, t );
    end
    % - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
    function res = time_from_L_angle( self, t, L )
      % TIME_FROM_L_ANGLE  Time at which the true longitude equals L.
      %
      %   res = A.time_from_L_angle( t, L )
      %
      % The result belongs to [t, t+period]; elliptic orbits only. t: base time
      % (lower bound of the result); L: true longitude [rad], any multiple of
      % 2*pi is accepted.
      res = AstroMexWrapper( 'time_from_L_angle', self.objectHandle, t, L );
    end
    % - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
    function res = radius( self, t )
      % RADIUS  Distance from the attractor at time t.
      %
      %   res = A.radius( t )
      %
      % t is an array of times, the result has the same shape.
      res = AstroMexWrapper( 'radius', self.objectHandle, t );
    end
    % - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
    function res = absolute_velocity( self, t )
      % ABSOLUTE_VELOCITY  Speed |v| at time t.
      %
      %   res = A.absolute_velocity( t )
      %
      % t is an array of times, the result has the same shape.
      res = AstroMexWrapper( 'absolute_velocity', self.objectHandle, t );
    end
    % - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
    function res = absolute_velocity_by_angle( self, L )
      % ABSOLUTE_VELOCITY_BY_ANGLE  Speed |v| at the true longitude L.
      %
      %   res = A.absolute_velocity_by_angle( L )
      res = AstroMexWrapper( 'absolute_velocity_by_angle', self.objectHandle, L );
    end
    % - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
    function L = L_from_true_anomaly( self, nu )
      % L_FROM_TRUE_ANOMALY  True longitude corresponding to the true anomaly nu [rad].
      %
      %   L = A.L_from_true_anomaly( nu )
      L = AstroMexWrapper( 'L_from_true_anomaly', self.objectHandle, nu );
    end
    % - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
    function res = radius_by_L( self, L )
      % RADIUS_BY_L  Distance from the attractor at the true longitude L.
      %
      %   res = A.radius_by_L( L )
      res = AstroMexWrapper( 'radius_by_L', self.objectHandle, L );
    end
    % - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
    function res = radius_by_L_D( self, L )
      % RADIUS_BY_L_D  First derivative d r / d L of the distance.
      %
      %   res = A.radius_by_L_D( L )
      res = AstroMexWrapper( 'radius_by_L_D', self.objectHandle, L );
    end
    % - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
    function res = radius_by_L_DD( self, L )
      % RADIUS_BY_L_DD  Second derivative d^2 r / d L^2 of the distance.
      %
      %   res = A.radius_by_L_DD( L )
      res = AstroMexWrapper( 'radius_by_L_DD', self.objectHandle, L );
    end
    % - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
    function res = E_angle( self, t )
      % E_ANGLE  Eccentric anomaly E(t) [rad] (elliptic orbits).
      %
      %   res = A.E_angle( t )
      %
      % Solution of E - e sin(E) = M(t) in [0,2*pi]. t is an array of times,
      % the result has the same shape.
      res = AstroMexWrapper( 'E_angle', self.objectHandle, t );
    end
    % - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
    function res = H_angle( self, t )
      % H_ANGLE  Hyperbolic anomaly H(t) [rad] (hyperbolic orbits).
      %
      %   res = A.H_angle( t )
      %
      % Solution of e sinh(H) - H = M(t). t is an array of times, the result
      % has the same shape.
      res = AstroMexWrapper( 'H_angle', self.objectHandle, t );
    end
    % - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
    function res = mean_anomaly_to_E( self, M, nderiv )
      % MEAN_ANOMALY_TO_E  E and its time derivatives for the mean anomaly M.ccentric anomaly E (elliptic orbits)
      %
      %   res = A.mean_anomaly_to_E( M, nderiv )
      %
      % M: mean anomaly [rad] (array of N values); nderiv: highest derivative
      % order (0..3). res is (nderiv+1) x N: res(1,:) is the anomaly,
      % res(k+1,:) its k-th time derivative along E - e sin(E) = M0 + Mdot
      % (t-t0).
      res = AstroMexWrapper( 'mean_anomaly_to_E', self.objectHandle, M, nderiv );
    end
    % - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
    function res = mean_anomaly_to_H( self, M, nderiv )
      % MEAN_ANOMALY_TO_H  H and its time derivatives for the mean anomaly M.yperbolic anomaly H (hyperbolic orbits)
      %
      %   res = A.mean_anomaly_to_H( M, nderiv )
      %
      % M: mean anomaly [rad] (array of N values); nderiv: highest derivative
      % order (0..3). res is (nderiv+1) x N: res(1,:) is the anomaly,
      % res(k+1,:) its k-th time derivative along E - e sin(E) = M0 + Mdot
      % (t-t0).
      res = AstroMexWrapper( 'mean_anomaly_to_H', self.objectHandle, M, nderiv );
    end
    % - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
    function res = eval_E( self, t, nderiv )
      % EVAL_E  Eccentric (elliptic) or hyperbolic (e>1) anomaly at time t and its time derivatives.
      %
      %   res = A.eval_E( t, nderiv )
      %
      % t: array of N times; nderiv: highest derivative order (0..3). res is
      % (nderiv+1) x N: res(1,:) is the value, res(k+1,:) its k-th time
      % derivative.
      res = AstroMexWrapper( 'eval_E', self.objectHandle, t, nderiv );
    end
    % - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
    function res = eval_L( self, t, nderiv )
      % EVAL_L  True longitude at time t and its time derivatives.
      %
      %   res = A.eval_L( t, nderiv )
      %
      % t: array of N times; nderiv: highest derivative order (0..3). res is
      % (nderiv+1) x N: res(1,:) is the value, res(k+1,:) its k-th time
      % derivative.
      res = AstroMexWrapper( 'eval_L', self.objectHandle, t, nderiv );
    end
    % - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
    function varargout = position( self, t )
      % POSITION  Position at time t.
      %
      %   P = A.position( t )
      %   [x,y,z] = A.position( t )
      %
      % t time is an array of N values; P is 3 x N, [x,y,z] return the three
      % rows (components in the inertial frame).
      res = AstroMexWrapper( 'position', self.objectHandle, t );
      if nargout <= 1
        varargout{1} = res;
      else
        varargout = { res(1,:), res(2,:), res(3,:) };
      end
    end
    % - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
    function varargout = velocity( self, t )
      % VELOCITY  Velocity at time t.
      %
      %   P = A.velocity( t )
      %   [x,y,z] = A.velocity( t )
      %
      % t time is an array of N values; P is 3 x N, [x,y,z] return the three
      % rows (components in the inertial frame).
      res = AstroMexWrapper( 'velocity', self.objectHandle, t );
      if nargout <= 1
        varargout{1} = res;
      else
        varargout = { res(1,:), res(2,:), res(3,:) };
      end
    end
    % - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
    function varargout = acceleration( self, t )
      % ACCELERATION  Time derivative of the velocity at time t.
      %
      %   P = A.acceleration( t )
      %   [x,y,z] = A.acceleration( t )
      %
      % t time is an array of N values; P is 3 x N, [x,y,z] return the three
      % rows (components in the inertial frame). It is the first time
      % derivative of the velocity of the unperturbed Keplerian motion.
      res = AstroMexWrapper( 'acceleration', self.objectHandle, t );
      if nargout <= 1
        varargout{1} = res;
      else
        varargout = { res(1,:), res(2,:), res(3,:) };
      end
    end
    % - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
    function varargout = jerk( self, t )
      % JERK  Second time derivative of the velocity at time t.
      %
      %   P = A.jerk( t )
      %   [x,y,z] = A.jerk( t )
      %
      % t time is an array of N values; P is 3 x N, [x,y,z] return the three
      % rows (components in the inertial frame).
      res = AstroMexWrapper( 'jerk', self.objectHandle, t );
      if nargout <= 1
        varargout{1} = res;
      else
        varargout = { res(1,:), res(2,:), res(3,:) };
      end
    end
    % - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
    function varargout = position_by_L( self, L )
      % POSITION_BY_L  Position at the true longitude L.
      %
      %   P = A.position_by_L( L )
      %   [x,y,z] = A.position_by_L( L )
      %
      % L true longitude [rad] is an array of N values; P is 3 x N, [x,y,z]
      % return the three rows (components in the inertial frame).
      res = AstroMexWrapper( 'position_by_L', self.objectHandle, L );
      if nargout <= 1
        varargout{1} = res;
      else
        varargout = { res(1,:), res(2,:), res(3,:) };
      end
    end
    % - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
    function varargout = velocity_by_L( self, L )
      % VELOCITY_BY_L  Velocity at the true longitude L.
      %
      %   P = A.velocity_by_L( L )
      %   [x,y,z] = A.velocity_by_L( L )
      %
      % L true longitude [rad] is an array of N values; P is 3 x N, [x,y,z]
      % return the three rows (components in the inertial frame).
      res = AstroMexWrapper( 'velocity_by_L', self.objectHandle, L );
      if nargout <= 1
        varargout{1} = res;
      else
        varargout = { res(1,:), res(2,:), res(3,:) };
      end
    end
    % - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
    function [P,V] = position_and_velocity( self, t )
      % POSITION_AND_VELOCITY  Position and velocity at time t (the Kepler equation is solved once).
      %
      %   [P,V] = A.position_and_velocity( t )
      %
      % t is an array of N times; P and V are 3 x N.
      [P,V] = AstroMexWrapper( 'position_and_velocity', self.objectHandle, t );
    end
    % - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
    function [P,V] = get_PV( self, t )
      % GET_PV  Same as position_and_velocity.
      %
      %   [P,V] = A.get_PV( t )
      [P,V] = AstroMexWrapper( 'position_and_velocity', self.objectHandle, t );
    end
    % - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
    function res = x_position( self, t )
      % X_POSITION  x component of the position at time t.
      %
      %   res = A.x_position( t )
      %
      % t is an array of times, the result has the same shape.
      res = AstroMexWrapper( 'x_position', self.objectHandle, t );
    end
    % - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
    function res = x_velocity( self, t )
      % X_VELOCITY  x component of the velocity at time t.
      %
      %   res = A.x_velocity( t )
      %
      % t is an array of times, the result has the same shape.
      res = AstroMexWrapper( 'x_velocity', self.objectHandle, t );
    end
    % - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
    function res = x_acceleration( self, t )
      % X_ACCELERATION  x component of the acceleration at time t.
      %
      %   res = A.x_acceleration( t )
      %
      % t is an array of times, the result has the same shape.
      res = AstroMexWrapper( 'x_acceleration', self.objectHandle, t );
    end
    % - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
    function res = x_jerk( self, t )
      % X_JERK  x component of the jerk at time t.
      %
      %   res = A.x_jerk( t )
      %
      % t is an array of times, the result has the same shape.
      res = AstroMexWrapper( 'x_jerk', self.objectHandle, t );
    end
    % - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
    function res = y_position( self, t )
      % Y_POSITION  y component of the position at time t.
      %
      %   res = A.y_position( t )
      %
      % t is an array of times, the result has the same shape.
      res = AstroMexWrapper( 'y_position', self.objectHandle, t );
    end
    % - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
    function res = y_velocity( self, t )
      % Y_VELOCITY  y component of the velocity at time t.
      %
      %   res = A.y_velocity( t )
      %
      % t is an array of times, the result has the same shape.
      res = AstroMexWrapper( 'y_velocity', self.objectHandle, t );
    end
    % - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
    function res = y_acceleration( self, t )
      % Y_ACCELERATION  y component of the acceleration at time t.
      %
      %   res = A.y_acceleration( t )
      %
      % t is an array of times, the result has the same shape.
      res = AstroMexWrapper( 'y_acceleration', self.objectHandle, t );
    end
    % - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
    function res = y_jerk( self, t )
      % Y_JERK  y component of the jerk at time t.
      %
      %   res = A.y_jerk( t )
      %
      % t is an array of times, the result has the same shape.
      res = AstroMexWrapper( 'y_jerk', self.objectHandle, t );
    end
    % - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
    function res = z_position( self, t )
      % Z_POSITION  z component of the position at time t.
      %
      %   res = A.z_position( t )
      %
      % t is an array of times, the result has the same shape.
      res = AstroMexWrapper( 'z_position', self.objectHandle, t );
    end
    % - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
    function res = z_velocity( self, t )
      % Z_VELOCITY  z component of the velocity at time t.
      %
      %   res = A.z_velocity( t )
      %
      % t is an array of times, the result has the same shape.
      res = AstroMexWrapper( 'z_velocity', self.objectHandle, t );
    end
    % - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
    function res = z_acceleration( self, t )
      % Z_ACCELERATION  z component of the acceleration at time t.
      %
      %   res = A.z_acceleration( t )
      %
      % t is an array of times, the result has the same shape.
      res = AstroMexWrapper( 'z_acceleration', self.objectHandle, t );
    end
    % - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
    function res = z_jerk( self, t )
      % Z_JERK  z component of the jerk at time t.
      %
      %   res = A.z_jerk( t )
      %
      % t is an array of times, the result has the same shape.
      res = AstroMexWrapper( 'z_jerk', self.objectHandle, t );
    end
    % - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
    function N = normal( self )
      % NORMAL  Unit normal to the orbital plane.
      %
      %   N = A.normal()
      %
      % 3 x 1 vector.
      N = AstroMexWrapper( 'normal', self.objectHandle );
    end
    % - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
    function M = ellipse_frame( self )
      % ELLIPSE_FRAME  Frame of the plane of the ellipse.
      %
      %   M = A.ellipse_frame()
      %
      % 3 x 3 rotation matrix whose ROWS are the unit vectors of the
      % equinoctial frame (f-hat, g-hat, w-hat) of the orbit expressed in the
      % inertial frame: the third is the normal to the orbit plane and a point
      % at true longitude L is r*(cos(L) f-hat + sin(L) g-hat) (M*v gives the
      % components of v in the frame).
      M = AstroMexWrapper( 'ellipse_frame', self.objectHandle );
    end
    % - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
    function M = local_frame_by_L( self, L )
      % LOCAL_FRAME_BY_L  Frame attached to the body (radial, transversal, normal) at the true longitude L.
      %
      %   M = A.local_frame_by_L( L )
      %
      % L is an array of N values; M is 3 x 3 (3 x 3 x N for N > 1), its ROWS
      % are the radial, transversal and normal unit vectors expressed in the
      % inertial frame (M*v gives the RTN components of the inertial vector v).
      M = AstroMexWrapper( 'local_frame_by_L', self.objectHandle, L );
    end
    % - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
    function M = local_frame( self, t )
      % LOCAL_FRAME  Frame attached to the body (radial, transversal, normal) at time t.
      %
      %   M = A.local_frame( t )
      %
      % t is an array of N times; M is 3 x 3 (3 x 3 x N for N > 1).
      M = AstroMexWrapper( 'local_frame', self.objectHandle, t );
    end
    % - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
    function G = theta0_EQ_gradient( self )
      % THETA0_EQ_GRADIENT  Gradient of the true anomaly theta0 at the epoch.
      %
      %   G = A.theta0_EQ_gradient()
      %
      % The gradient is the 6 x 1 vector of the derivatives with respect to
      % (p,f,g,h,k,L0) of the elements and the epoch value: it is the
      % derivative of the quantity with respect to the equinoctial elements
      % p,f,g,h,k and the true longitude L0 at the epoch.
      G = AstroMexWrapper( 'theta0_EQ_gradient', self.objectHandle );
    end
    % - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
    function G = M0_EQ_gradient( self )
      % M0_EQ_GRADIENT  Gradient of the mean anomaly M0 at the epoch.
      %
      %   G = A.M0_EQ_gradient()
      %
      % The gradient is the 6 x 1 vector of the derivatives with respect to
      % (p,f,g,h,k,L0) of the elements and the epoch value: it is the
      % derivative of the quantity with respect to the equinoctial elements
      % p,f,g,h,k and the true longitude L0 at the epoch.
      G = AstroMexWrapper( 'M0_EQ_gradient', self.objectHandle );
    end
    % - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
    function G = E0_EQ_gradient( self )
      % E0_EQ_GRADIENT  Gradient of the eccentric anomaly E0 at the epoch.
      %
      %   G = A.E0_EQ_gradient()
      %
      % The gradient is the 6 x 1 vector of the derivatives with respect to
      % (p,f,g,h,k,L0) of the elements and the epoch value: it is the
      % derivative of the quantity with respect to the equinoctial elements
      % p,f,g,h,k and the true longitude L0 at the epoch.
      G = AstroMexWrapper( 'E0_EQ_gradient', self.objectHandle );
    end
    % - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
    function G = H0_EQ_gradient( self )
      % H0_EQ_GRADIENT  Gradient of the hyperbolic anomaly H0 at the epoch.
      %
      %   G = A.H0_EQ_gradient()
      %
      % The gradient is the 6 x 1 vector of the derivatives with respect to
      % (p,f,g,h,k,L0) of the elements and the epoch value: it is the
      % derivative of the quantity with respect to the equinoctial elements
      % p,f,g,h,k and the true longitude L0 at the epoch.
      G = AstroMexWrapper( 'H0_EQ_gradient', self.objectHandle );
    end
    % - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
    function [val,G] = E_EQ_gradient( self, t )
      % E_EQ_GRADIENT  Value and gradient of the eccentric anomaly E(t).
      %
      %   [val,G] = A.E_EQ_gradient( t )
      %
      % t is an array of N times; val has the shape of t and G is 6 x N:
      % derivatives with respect to the elements (p,f,g,h,k,L0).
      [val,G] = AstroMexWrapper( 'E_EQ_gradient', self.objectHandle, t );
    end
    % - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
    function [val,G] = H_EQ_gradient( self, t )
      % H_EQ_GRADIENT  Value and gradient of the hyperbolic anomaly H(t).
      %
      %   [val,G] = A.H_EQ_gradient( t )
      %
      % t is an array of N times; val has the shape of t and G is 6 x N:
      % derivatives with respect to the elements (p,f,g,h,k,L0).
      [val,G] = AstroMexWrapper( 'H_EQ_gradient', self.objectHandle, t );
    end
    % - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
    function [val,G] = L_orbital_EQ_gradient( self, t )
      % L_ORBITAL_EQ_GRADIENT  Value and gradient of the true longitude L(t).
      %
      %   [val,G] = A.L_orbital_EQ_gradient( t )
      %
      % t is an array of N times; val has the shape of t and G is 6 x N:
      % derivatives with respect to the elements (p,f,g,h,k,L0).
      [val,G] = AstroMexWrapper( 'L_orbital_EQ_gradient', self.objectHandle, t );
    end
    % - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
    function G = radius_EQ_gradient( self, t )
      % RADIUS_EQ_GRADIENT  Gradient of the distance r(t).
      %
      %   G = A.radius_EQ_gradient( t )
      %
      % t is an array of N times; G is 6 x N: derivatives with respect to the
      % elements (p,f,g,h,k,L0).
      G = AstroMexWrapper( 'radius_EQ_gradient', self.objectHandle, t );
    end
    % - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
    function G = absolute_velocity_EQ_gradient( self, t )
      % ABSOLUTE_VELOCITY_EQ_GRADIENT  Gradient of the speed |v|(t).
      %
      %   G = A.absolute_velocity_EQ_gradient( t )
      %
      % t is an array of N times; G is 6 x N: derivatives with respect to the
      % elements (p,f,g,h,k,L0).
      G = AstroMexWrapper( 'absolute_velocity_EQ_gradient', self.objectHandle, t );
    end
    % - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
    function J = position0_EQ_jacobian( self, L0 )
      % POSITION0_EQ_JACOBIAN  3 x 6 Jacobian of the position at the true longitude L0.
      %
      %   J = A.position0_EQ_jacobian( L0 )
      %
      % L0 is a scalar. J(:,k) is the derivative with respect to the k-th
      % element of (p,f,g,h,k,L0).
      J = AstroMexWrapper( 'position0_EQ_jacobian', self.objectHandle, L0 );
    end
    % - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
    function J = velocity0_EQ_jacobian( self, L0 )
      % VELOCITY0_EQ_JACOBIAN  3 x 6 Jacobian of the velocity at the true longitude L0.
      %
      %   J = A.velocity0_EQ_jacobian( L0 )
      %
      % L0 is a scalar. J(:,k) is the derivative with respect to the k-th
      % element of (p,f,g,h,k,L0).
      J = AstroMexWrapper( 'velocity0_EQ_jacobian', self.objectHandle, L0 );
    end
    % - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
    function J = position_EQ_jacobian( self, t )
      % POSITION_EQ_JACOBIAN  3 x 6 Jacobian of the position at time t.
      %
      %   J = A.position_EQ_jacobian( t )
      %
      % t is a scalar. J(:,k) is the derivative with respect to the k-th
      % element of (p,f,g,h,k,L0).
      J = AstroMexWrapper( 'position_EQ_jacobian', self.objectHandle, t );
    end
    % - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
    function J = velocity_EQ_jacobian( self, t )
      % VELOCITY_EQ_JACOBIAN  3 x 6 Jacobian of the velocity at time t.
      %
      %   J = A.velocity_EQ_jacobian( t )
      %
      % t is a scalar. J(:,k) is the derivative with respect to the k-th
      % element of (p,f,g,h,k,L0).
      J = AstroMexWrapper( 'velocity_EQ_jacobian', self.objectHandle, t );
    end
    % - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
    function J = position_EQ_jacobian_FD( self, t )
      % POSITION_EQ_JACOBIAN_FD  3 x 6 Jacobian of the position at time t (finite differences).
      %
      %   J = A.position_EQ_jacobian_FD( t )
      %
      % t is a scalar. J(:,k) is the derivative with respect to the k-th
      % element of (p,f,g,h,k,L0).
      J = AstroMexWrapper( 'position_EQ_jacobian_FD', self.objectHandle, t );
    end
    % - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
    function J = velocity_EQ_jacobian_FD( self, t )
      % VELOCITY_EQ_JACOBIAN_FD  3 x 6 Jacobian of the velocity at time t (finite differences).
      %
      %   J = A.velocity_EQ_jacobian_FD( t )
      %
      % t is a scalar. J(:,k) is the derivative with respect to the k-th
      % element of (p,f,g,h,k,L0).
      J = AstroMexWrapper( 'velocity_EQ_jacobian_FD', self.objectHandle, t );
    end

  end

end

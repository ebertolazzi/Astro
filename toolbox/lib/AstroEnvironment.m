% ASTROENVIRONMENT  Perturbing environment of a planet (J2, drag) and helpers.
%
%   env = AstroEnvironment()
%   env = AstroEnvironment( 'j2', 1.08262668e-3, 'planet_radius', 6378137, ... )
%   env = AstroEnvironment( S )          S: struct with the same field names
%
% Handle class mirroring the struct AstroLib::Environment of
% include/Astro/Environment.hxx: the parameters are properties and the methods
% acceleration and acceleration_rtn compute the perturbing acceleration of a
% spacecraft due to the zonal harmonic J2 and to the atmospheric drag. The
% static methods give the calendar conversions (Julian dates), the Earth dipole
% magnetic field and the Keplerian elements at J2000 of the Earth and the Moon.
% Ported from the library Astro of Davide Stocco
% (https://github.com/StoccoDavide/Astro).
%
% Example
%
%   env = AstroEnvironment( 'j2', AstroUnits.J2Earth, ...
%                           'planet_radius', AstroUnits.radiusEarth_km );
%   a   = env.acceleration( [7000;0;0], [0;7.5;0], AstroUnits.muEarth_km3s2 );
%
% See also AstroSunAnalytic, AstroDynamics, AstroUnits.
%

% Part of the MATLAB toolbox of Astro (https://github.com/ebertolazzi/Astro)
% Copyright (c) Enrico Bertolazzi 2016-2026. All rights reserved.
% See the file license.txt for more details.

classdef AstroEnvironment < handle

  properties
    % Zonal harmonic J2 (zero to neglect it).
    j2 = 0;
    % Equatorial radius R of the planet [L].
    planet_radius = 0;
    % Drag factor beta*rho0 [1/L] (zero to neglect the drag).
    drag = 0;
    % Radius r0 of the reference density rho0 [L].
    drag_radius = 1;
    % Scale height H of the atmosphere [L].
    scale_height = 1;
    % Rotation rate of the planet and its atmosphere [1/T].
    planet_rate = 0;
    % Drop the in-plane short-period terms of J2.
    j2_mean_inplane = false;
  end

  properties (Constant)
    % Magnetic dipole moment of the Earth [T m^3].
    EarthMagneticMoment_Tm3 = AstroEnvironmentMexWrapper( 'constant', 'EarthMagneticMoment_Tm3' );
    % Mean anomaly of the Earth at J2000 [deg] (L - varpi).
    Earth_M0_J2000_deg = AstroEnvironmentMexWrapper( 'constant', 'Earth_M0_J2000_deg' );
    % Mean anomaly of the Moon at J2000 [deg].
    Moon_M0_J2000_deg = AstroEnvironmentMexWrapper( 'constant', 'Moon_M0_J2000_deg' );
  end

  methods

    % - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
    function self = AstroEnvironment( varargin )
      % ASTROENVIRONMENT  Create an environment (default: no perturbation).
      %
      %   env = AstroEnvironment()
      %   env = AstroEnvironment( 'j2', 1.08e-3, 'planet_radius', 6378, ... )
      %   env = AstroEnvironment( S )
      %
      % The parameters are given as name/value pairs or as the fields of a
      % struct: j2, planet_radius, drag, drag_radius, scale_height, planet_rate,
      % j2_mean_inplane (see the properties).
      if nargin == 1 && isstruct( varargin{1} )
        S = varargin{1};
        names = fieldnames( S );
        for k = 1:numel( names )
          self.(names{k}) = S.(names{k});
        end
      elseif mod( nargin, 2 ) == 0
        for k = 1:2:nargin
          self.(varargin{k}) = varargin{k+1};
        end
      else
        error( 'AstroEnvironment:constructor', 'expected name/value pairs or a struct' );
      end
    end

    % - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
    function S = to_struct( self )
      % TO_STRUCT  Struct with the parameters of the environment.
      %
      %   S = env.to_struct()
      %
      % Fields j2, planet_radius, drag, drag_radius, scale_height, planet_rate,
      % j2_mean_inplane.
      S = struct( 'j2', self.j2, 'planet_radius', self.planet_radius, 'drag', self.drag, ...
                 'drag_radius', self.drag_radius, 'scale_height', self.scale_height, ...
                 'planet_rate', self.planet_rate, 'j2_mean_inplane', logical( self.j2_mean_inplane ) );
    end
    % - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
    function A = acceleration( self, P, V, muS )
      % ACCELERATION  Perturbing acceleration (J2 and drag) in the inertial frame.
      %
      %   A = env.acceleration( P, V, muS )
      %
      % P, V: position and velocity of the spacecraft in the inertial planet-
      % centred frame whose xy plane is the equator (3 x N); muS: gravitational
      % parameter of the planet. A is the acceleration 3 x N, in the same
      % inertial frame, due to the zonal harmonic J2 and to the atmospheric
      % drag (the Keplerian attraction is not included).
      A = AstroEnvironmentMexWrapper( 'acceleration', self.to_struct(), P, V, muS );
    end
    % - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
    function A = acceleration_rtn( self, P, V, muS )
      % ACCELERATION_RTN  Perturbing acceleration (J2 and drag) in the RTN frame.
      %
      %   A = env.acceleration_rtn( P, V, muS )
      %
      % Same as acceleration, with the components along the radial, transversal
      % and normal directions of the state (P,V). It is the Trtn argument of
      % AstroDynamics.*_eom.
      A = AstroEnvironmentMexWrapper( 'acceleration_rtn', self.to_struct(), P, V, muS );
    end

  end

  methods (Static)

    function JD = julian_date( year, month, day )
      % JULIAN_DATE  Julian date of a calendar date.
      %
      %   JD = AstroEnvironment.julian_date( year, month, day )
      %
      % Gregorian calendar date (Meeus, Astronomical Algorithms, chapter 7):
      % year and month are integers, day is the day of the month and may have a
      % fractional part (julian_date(2000,1,1.5) is AstroUnits.J2000_JD); for
      % an integer day the result is the Julian date at 0h. Arrays are
      % evaluated item by item.
      JD = AstroEnvironmentMexWrapper( 'julian_date', year, month, day );
    end
    % - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
    function MJD = modified_julian_date( year, month, day )
      % MODIFIED_JULIAN_DATE  Modified Julian date (JD-2400000.5) of a calendar date.
      %
      %   MJD = AstroEnvironment.modified_julian_date( year, month, day )
      %
      % Arguments as in julian_date.
      MJD = AstroEnvironmentMexWrapper( 'modified_julian_date', year, month, day );
    end
    % - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
    function [year,month,day] = JD_to_date( JD )
      % JD_TO_DATE  Calendar date (integer day) of a Julian date.
      %
      %   [year,month,day] = AstroEnvironment.JD_to_date( JD )
      %
      % The day is the integer day of the month: the fraction of the day is
      % dropped.
      [year,month,day] = AstroEnvironmentMexWrapper( 'JD_to_date', JD );
    end
    % - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
    function [year,month,day] = MJD_to_date( MJD )
      % MJD_TO_DATE  Calendar date (integer day) of a modified Julian date.
      %
      %   [year,month,day] = AstroEnvironment.MJD_to_date( MJD )
      %
      % The day is the integer day of the month: the fraction of the day is
      % dropped.
      [year,month,day] = AstroEnvironmentMexWrapper( 'MJD_to_date', MJD );
    end
    % - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
    function B = earth_magnetic_field_dipole( position )
      % EARTH_MAGNETIC_FIELD_DIPOLE  Magnetic field of the Earth in the dipole model.
      %
      %   B = AstroEnvironment.earth_magnetic_field_dipole( position )
      %
      % Centred dipole aligned with the z axis (the tilt of about 9.6 degrees
      % is neglected). position is the position (3 x N) in the Earth-centred
      % frame IN KM; B is the field 3 x N IN nT (zero if the distance is
      % smaller than 1e-8 km).
      B = AstroEnvironmentMexWrapper( 'earth_magnetic_field_dipole', position );
    end
    % - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
    function K = earth_keplerian_J2000
      % EARTH_KEPLERIAN_J2000  Keplerian elements of the Earth at J2000.
      %
      %   K = AstroEnvironment.earth_keplerian_J2000()
      %
      % Elements of the Earth-Moon barycenter around the Sun, mean ecliptic and
      % equinox of J2000 (Standish, JPL): struct with the fields a [UA], e, i,
      % Omega, omega [rad]. The mean anomaly at J2000 is
      % AstroEnvironment.Earth_M0_J2000_deg.
      K = AstroEnvironmentMexWrapper( 'earth_keplerian_J2000' );
    end
    % - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
    function K = moon_keplerian_J2000
      % MOON_KEPLERIAN_J2000  Keplerian elements of the Moon at J2000.
      %
      %   K = AstroEnvironment.moon_keplerian_J2000()
      %
      % Elements of the Moon around the Earth: struct with the fields a [UA],
      % e, i, Omega, omega [rad]. The mean anomaly at J2000 is
      % AstroEnvironment.Moon_M0_J2000_deg.
      K = AstroEnvironmentMexWrapper( 'moon_keplerian_J2000' );
    end

  end

end

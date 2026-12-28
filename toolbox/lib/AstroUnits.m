% ASTROUNITS  Physical constants, unit conversions and angle helpers.
%
% Constants of include/Astro/Units.hxx as constant properties (AstroUnits.one_UA_to_km,
% AstroUnits.muSun_UA3DAY2, ...) and static conversion functions. The
% heliocentric units of the library are the astronomical unit (UA), the day and
% the kilogram. Example:
%
%   v_kms = AstroUnits.UA_by_DAY_to_km_by_s( 0.0172 );
%
% See also Astro, AstroEnvironment.
%

% Part of the MATLAB toolbox of Astro (https://github.com/ebertolazzi/Astro)
% Copyright (c) Enrico Bertolazzi 2016-2026. All rights reserved.
% See the file license.txt for more details.

classdef AstroUnits

  properties (Constant)
    % One astronomical unit [km/UA].
    one_UA_to_km = AstroUnitsMexWrapper( 'constant', 'one_UA_to_km' );

    % One day [s/day].
    one_DAY_to_second = AstroUnitsMexWrapper( 'constant', 'one_DAY_to_second' );

    % One km [UA/km].
    one_km_to_UA = AstroUnitsMexWrapper( 'constant', 'one_km_to_UA' );

    % One m [UA/m].
    one_m_to_UA = AstroUnitsMexWrapper( 'constant', 'one_m_to_UA' );

    % One second [day/s].
    one_second_to_DAY = AstroUnitsMexWrapper( 'constant', 'one_second_to_DAY' );

    % One Newton [kg UA/day^2].
    oneNewton_to_kg_UA_DAY2 = AstroUnitsMexWrapper( 'constant', 'oneNewton_to_kg_UA_DAY2' );

    % Standard gravity g0 [m/s^2].
    gravity_kg_m_s2 = AstroUnitsMexWrapper( 'constant', 'gravity_kg_m_s2' );

    % Standard gravity g0 [UA/day^2].
    gravity_kg_UA_DAY2 = AstroUnitsMexWrapper( 'constant', 'gravity_kg_UA_DAY2' );

    % Gravitational parameter of the Sun [km^3/s^2].
    muSun_km3s2 = AstroUnitsMexWrapper( 'constant', 'muSun_km3s2' );

    % Gravitational parameter of the Sun [UA^3/day^2].
    muSun_UA3DAY2 = AstroUnitsMexWrapper( 'constant', 'muSun_UA3DAY2' );

    % Conversion factor km^3/s^2 -> UA^3/day^2.
    km3s2_to_UA3DAY2 = AstroUnitsMexWrapper( 'constant', 'km3s2_to_UA3DAY2' );

    % Conversion factor UA^3/day^2 -> km^3/s^2.
    UA3DAY2_to_km3s2 = AstroUnitsMexWrapper( 'constant', 'UA3DAY2_to_km3s2' );

    % Conversion factor km^3/s^2 -> km^3/day^2.
    km3s2_to_km3DAY2 = AstroUnitsMexWrapper( 'constant', 'km3s2_to_km3DAY2' );

    % Mass of the Sun [kg].
    massSun_kg = AstroUnitsMexWrapper( 'constant', 'massSun_kg' );

    % Radius of the Sun [km].
    radiusSun_km = AstroUnitsMexWrapper( 'constant', 'radiusSun_km' );

    % Radius of the Sun [UA].
    radiusSun_UA = AstroUnitsMexWrapper( 'constant', 'radiusSun_UA' );

    % Mass of the Earth [kg].
    massEarth_kg = AstroUnitsMexWrapper( 'constant', 'massEarth_kg' );

    % Equatorial radius of the Earth [km].
    radiusEarth_km = AstroUnitsMexWrapper( 'constant', 'radiusEarth_km' );

    % Equatorial radius of the Earth [UA].
    radiusEarth_UA = AstroUnitsMexWrapper( 'constant', 'radiusEarth_UA' );

    % Gravitational parameter of the Earth [km^3/s^2].
    muEarth_km3s2 = AstroUnitsMexWrapper( 'constant', 'muEarth_km3s2' );

    % Gravitational parameter of the Earth [km^3/day^2].
    muEarth_km3DAY2 = AstroUnitsMexWrapper( 'constant', 'muEarth_km3DAY2' );

    % Gravitational parameter of the Earth [UA^3/day^2].
    muEarth_UA3DAY2 = AstroUnitsMexWrapper( 'constant', 'muEarth_UA3DAY2' );

    % Zonal harmonic J2 of the Earth.
    J2Earth = AstroUnitsMexWrapper( 'constant', 'J2Earth' );

    % Mass of the Moon [kg].
    massMoon_kg = AstroUnitsMexWrapper( 'constant', 'massMoon_kg' );

    % Radius of the Moon [km].
    radiusMoon_km = AstroUnitsMexWrapper( 'constant', 'radiusMoon_km' );

    % Radius of the Moon [UA].
    radiusMoon_UA = AstroUnitsMexWrapper( 'constant', 'radiusMoon_UA' );

    % Gravitational parameter of the Moon [m^3/s^2].
    muMoon_m3s2 = AstroUnitsMexWrapper( 'constant', 'muMoon_m3s2' );

    % Gravitational parameter of the Moon [km^3/s^2].
    muMoon_km3s2 = AstroUnitsMexWrapper( 'constant', 'muMoon_km3s2' );

    % Gravitational parameter of the Moon [UA^3/day^2].
    muMoon_UA3DAY2 = AstroUnitsMexWrapper( 'constant', 'muMoon_UA3DAY2' );

    % Julian date of the epoch J2000.0 (2000-01-01 12:00 TT).
    J2000_JD = AstroUnitsMexWrapper( 'constant', 'J2000_JD' );

    % Modified Julian date of the epoch J2000.0.
    J2000_MJD = AstroUnitsMexWrapper( 'constant', 'J2000_MJD' );
  end

  methods (Static)

    function S = constants
      % CONSTANTS  Struct with all the constants.
      %
      %   S = AstroUnits.constants()
      %
      % The fields have the names of the constant properties of the class.
      S = AstroUnitsMexWrapper( 'constants' );
    end
    % - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
    function names = constant_names
      % CONSTANT_NAMES  Cell array with the names of the constants.
      %
      %   names = AstroUnits.constant_names()
      names = AstroUnitsMexWrapper( 'constant_names' );
    end
    % - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
    function y = UA_to_km( x )
      % UA_TO_KM  Convert a length from UA to km.
      %
      %   y = AstroUnits.UA_to_km( x )
      %
      % x is an array, the result has the same shape.
      y = AstroUnitsMexWrapper( 'UA_to_km', x );
    end
    % - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
    function y = UA_by_DAY_to_km_by_s( x )
      % UA_BY_DAY_TO_KM_BY_S  Convert a velocity from UA/day to km/s.
      %
      %   y = AstroUnits.UA_by_DAY_to_km_by_s( x )
      %
      % x is an array, the result has the same shape.
      y = AstroUnitsMexWrapper( 'UA_by_DAY_to_km_by_s', x );
    end
    % - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
    function y = UA_by_DAY2_to_km_by_s2( x )
      % UA_BY_DAY2_TO_KM_BY_S2  Convert an acceleration from UA/day^2 to km/s^2.
      %
      %   y = AstroUnits.UA_by_DAY2_to_km_by_s2( x )
      %
      % x is an array, the result has the same shape.
      y = AstroUnitsMexWrapper( 'UA_by_DAY2_to_km_by_s2', x );
    end
    % - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
    function y = UA_by_DAY3_to_km_by_s3( x )
      % UA_BY_DAY3_TO_KM_BY_S3  Convert a jerk from UA/day^3 to km/s^3.
      %
      %   y = AstroUnits.UA_by_DAY3_to_km_by_s3( x )
      %
      % x is an array, the result has the same shape.
      y = AstroUnitsMexWrapper( 'UA_by_DAY3_to_km_by_s3', x );
    end
    % - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
    function rad = degrees_to_radiants( deg )
      % DEGREES_TO_RADIANTS  Convert degrees to radians.
      %
      %   rad = AstroUnits.degrees_to_radiants( deg )
      %
      % deg is an array, the result has the same shape.
      rad = AstroUnitsMexWrapper( 'degrees_to_radiants', deg );
    end
    % - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
    function deg = radiants_to_degrees( rad )
      % RADIANTS_TO_DEGREES  Convert radians to degrees.
      %
      %   deg = AstroUnits.radiants_to_degrees( rad )
      %
      % rad is an array, the result has the same shape.
      deg = AstroUnitsMexWrapper( 'radiants_to_degrees', rad );
    end
    % - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
    function res = angle_in_range( ang )
      % ANGLE_IN_RANGE  Reduce an angle to the range [0,2*pi].
      %
      %   res = AstroUnits.angle_in_range( ang )
      %
      % Adds or removes multiples of 2*pi; ang is an array [rad].
      res = AstroUnitsMexWrapper( 'angle_in_range', ang );
    end
    % - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
    function res = angle_in_range_symm( ang )
      % ANGLE_IN_RANGE_SYMM  Reduce an angle to the range [-pi,pi].
      %
      %   res = AstroUnits.angle_in_range_symm( ang )
      %
      % Adds or removes multiples of 2*pi; ang is an array [rad].
      res = AstroUnitsMexWrapper( 'angle_in_range_symm', ang );
    end

  end

end

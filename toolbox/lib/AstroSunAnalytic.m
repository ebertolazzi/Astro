% ASTROSUNANALYTIC  Analytic direction of the Sun seen from the Earth.
%
%   sun = AstroSunAnalytic( epoch_days, time_unit )
%
% Handle class wrapping the C++ class AstroLib::SunAnalytic of
% include/Astro/Environment.hxx. The problem starts at epoch_days days after
% J2000.0 (TT) and the time unit of the problem is time_unit seconds; the
% methods give the unit vector towards the Sun and its time derivative.
% Ported from the library Astro of Davide Stocco
% (https://github.com/StoccoDavide/Astro).
%
%   sun = AstroSunAnalytic( 0, 86400 );    % time in days from J2000.0
%   S   = sun.direction( 0:10:365 );
%
% See also AstroEnvironment.
%

% Part of the MATLAB toolbox of Astro (https://github.com/ebertolazzi/Astro)
% Copyright (c) Enrico Bertolazzi 2016-2026. All rights reserved.
% See the file license.txt for more details.

classdef AstroSunAnalytic < handle

  properties (SetAccess = private, Hidden = true)
    % handle of the underlying C++ object
    objectHandle;
    call_delete;
  end

  methods

    % - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
    function self = AstroSunAnalytic( epoch_days, time_unit )
      % ASTROSUNANALYTIC  Create the model of the Sun.
      %
      %   sun = AstroSunAnalytic( epoch_days, time_unit )
      %
      % epoch_days: days from J2000.0 (TT) at the time zero of the problem;
      % time_unit: seconds per time unit of the problem.
      self.objectHandle = AstroEnvironmentMexWrapper( 'sun_new', epoch_days, time_unit );
      self.call_delete  = true;
    end

    % - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
    function delete( self )
      % DELETE  Destroy the underlying C++ object.
      if self.call_delete
        AstroEnvironmentMexWrapper( 'sun_delete', self.objectHandle );
      end
      self.call_delete  = false;
      self.objectHandle = 0;
    end

    % - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
    function obj = copy( self )
      % COPY  Independent copy of the object.
      %
      %   sun2 = sun.copy()
      obj = AstroSunAnalytic( 0, 1 );
      AstroEnvironmentMexWrapper( 'sun_delete', obj.objectHandle );
      obj.objectHandle = AstroEnvironmentMexWrapper( 'sun_copy', self.objectHandle );
    end

    % - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
    function res = epoch_days( self )
      % EPOCH_DAYS  Days from J2000.0 (TT) at the time zero of the problem.
      %
      %   res = sun.epoch_days()
      res = AstroEnvironmentMexWrapper( 'sun_epoch_days', self.objectHandle );
    end
    % - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
    function res = time_unit( self )
      % TIME_UNIT  Seconds per time unit of the problem.
      %
      %   res = sun.time_unit()
      res = AstroEnvironmentMexWrapper( 'sun_time_unit', self.objectHandle );
    end
    % - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
    function S = direction( self, t )
      % DIRECTION  Unit vector from the planet to the Sun at time t.
      %
      %   S = sun.direction( t )
      %
      % Low-precision formula of the Astronomical Almanac (about 0.01 degrees
      % between 1950 and 2050). t is an array of N times (time unit of the
      % problem, from the time zero); S is 3 x N in the equatorial (GCRF)
      % frame.
      S = AstroEnvironmentMexWrapper( 'sun_direction', self.objectHandle, t );
    end
    % - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
    function dS = rate( self, t )
      % RATE  Time derivative of the direction of the Sun at time t.
      %
      %   dS = sun.rate( t )
      %
      % t is an array of N times; dS is 3 x N (per time unit of the problem).
      dS = AstroEnvironmentMexWrapper( 'sun_rate', self.objectHandle, t );
    end

  end

end

% ASTROROCKET  Equations of motion of a rocket under thrust.
%
% Static functions wrapping include/Astro/Rocket.hxx: right hand side of the
% equations of motion of a body of mass m under the thrust T = (T_r,T_t,T_n)
% given in the RTN frame, in Cartesian coordinates and in modified equinoctial
% elements, ready for ode45:
%
%   f = @(t,Z) AstroRocket.odeEQ( [0;1e-5;0], 1, mu, Z );
%
% See also AstroDynamics, AstroKepler.
%

% Part of the MATLAB toolbox of Astro (https://github.com/ebertolazzi/Astro)
% Copyright (c) Enrico Bertolazzi 2016-2026. All rights reserved.
% See the file license.txt for more details.

classdef AstroRocket

  methods (Static)

    function res = odeXYZ( Thrust, m, mu, Z )
      % ODEXYZ  Equations of motion of a rocket in Cartesian coordinates.
      %
      %   res = AstroRocket.odeXYZ( Thrust, m, mu, Z )
      %
      % Thrust = (Thrust_r;Thrust_t;Thrust_n) is the thrust in the RTN frame (3
      % x N), m the mass, mu the gravitational parameter, Z = (x;y;z;vx;vy;vz)
      % the state (6 x N). res is 6 x N: (v; T/m - mu r/|r|^3).
      res = AstroRocketMexWrapper( 'odeXYZ', Thrust, m, mu, Z );
    end
    % - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
    function res = odeEQ( Thrust, m, mu, Z, varargin )
      % ODEEQ  Equations of motion of a rocket in modified equinoctial elements.
      %
      %   res = AstroRocket.odeEQ( Thrust, m, mu, Z [, retrograde] )
      %
      % Thrust = (Thrust_r;Thrust_t;Thrust_n) is the thrust in the RTN frame (3
      % x N), m the mass, mu the gravitational parameter, Z = (p;f;g;h;k;L) (6
      % x N); retrograde selects the representation (default false). res is 6 x
      % N: time derivatives of (p,f,g,h,k,L) (Gauss variational equations, see
      % AstroKepler.equinoctial_matrix).
      res = AstroRocketMexWrapper( 'odeEQ', Thrust, m, mu, Z, varargin{:} );
    end

  end

end

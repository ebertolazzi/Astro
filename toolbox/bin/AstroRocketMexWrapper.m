function varargout = AstroRocketMexWrapper( varargin )
% ASTROROCKETMEXWRAPPER  MEX interface of the class AstroRocket (rocket equations of motion).
%
%   res = AstroRocketMexWrapper( 'odeXYZ' | 'odeEQ', Thrust, m, mu, Z [, retrograde] )
%
% This file only provides the help text: the MEX file AstroRocketMexWrapper is built
% by CMake (run astro_build in the toolbox directory, or
% "cmake -S . -B build; cmake --build build" from a shell). Use the MATLAB
% class instead of calling the MEX file directly.
  error( 'Astro:mex', ['AstroRocketMexWrapper undefined: build the MEX files running ' ...
         '"astro_build" in the toolbox directory'] );
end

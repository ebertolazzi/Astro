function varargout = AstroDynamicsMexWrapper( varargin )
% ASTRODYNAMICSMEXWRAPPER  MEX interface of the class AstroDynamics (quaternions and equations of motion).
%
%   res = AstroDynamicsMexWrapper( 'function', ... )
%
% This file only provides the help text: the MEX file AstroDynamicsMexWrapper is built
% by CMake (run astro_build in the toolbox directory, or
% "cmake -S . -B build; cmake --build build" from a shell). Use the MATLAB
% class instead of calling the MEX file directly.
  error( 'Astro:mex', ['AstroDynamicsMexWrapper undefined: build the MEX files running ' ...
         '"astro_build" in the toolbox directory'] );
end

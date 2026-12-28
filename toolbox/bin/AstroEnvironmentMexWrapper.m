function varargout = AstroEnvironmentMexWrapper( varargin )
% ASTROENVIRONMENTMEXWRAPPER  MEX interface of the classes AstroEnvironment and AstroSunAnalytic.
%
%   res = AstroEnvironmentMexWrapper( 'function', ... )
%
% This file only provides the help text: the MEX file AstroEnvironmentMexWrapper is built
% by CMake (run astro_build in the toolbox directory, or
% "cmake -S . -B build; cmake --build build" from a shell). Use the MATLAB
% class instead of calling the MEX file directly.
  error( 'Astro:mex', ['AstroEnvironmentMexWrapper undefined: build the MEX files running ' ...
         '"astro_build" in the toolbox directory'] );
end

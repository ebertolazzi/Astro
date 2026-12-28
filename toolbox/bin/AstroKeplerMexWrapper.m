function varargout = AstroKeplerMexWrapper( varargin )
% ASTROKEPLERMEXWRAPPER  MEX interface of the class AstroKepler (Keplerian orbits, anomalies, element conversions, RTN frames).
%
%   res = AstroKeplerMexWrapper( 'function', ... )
%
% This file only provides the help text: the MEX file AstroKeplerMexWrapper is built
% by CMake (run astro_build in the toolbox directory, or
% "cmake -S . -B build; cmake --build build" from a shell). Use the MATLAB
% class instead of calling the MEX file directly.
  error( 'Astro:mex', ['AstroKeplerMexWrapper undefined: build the MEX files running ' ...
         '"astro_build" in the toolbox directory'] );
end

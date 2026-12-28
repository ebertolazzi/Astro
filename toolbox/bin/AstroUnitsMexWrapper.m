function varargout = AstroUnitsMexWrapper( varargin )
% ASTROUNITSMEXWRAPPER  MEX interface of the class AstroUnits (constants, conversions, angles).
%
%   res = AstroUnitsMexWrapper( 'constant', name )
%
% This file only provides the help text: the MEX file AstroUnitsMexWrapper is built
% by CMake (run astro_build in the toolbox directory, or
% "cmake -S . -B build; cmake --build build" from a shell). Use the MATLAB
% class instead of calling the MEX file directly.
  error( 'Astro:mex', ['AstroUnitsMexWrapper undefined: build the MEX files running ' ...
         '"astro_build" in the toolbox directory'] );
end

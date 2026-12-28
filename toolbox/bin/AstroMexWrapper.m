function varargout = AstroMexWrapper( varargin )
% ASTROMEXWRAPPER  MEX interface of the class Astro.
%
%   obj = AstroMexWrapper( 'new' [, name] );  AstroMexWrapper( 'delete', obj );  res = AstroMexWrapper( 'method', obj, ... )
%
% This file only provides the help text: the MEX file AstroMexWrapper is built
% by CMake (run astro_build in the toolbox directory, or
% "cmake -S . -B build; cmake --build build" from a shell). Use the MATLAB
% class instead of calling the MEX file directly.
  error( 'Astro:mex', ['AstroMexWrapper undefined: build the MEX files running ' ...
         '"astro_build" in the toolbox directory'] );
end

function varargout = AstroTransferMexWrapper( varargin )
% ASTROTRANSFERMEXWRAPPER  MEX interface of the class AstroTransfer (Lambert, minimum DeltaV).
%
%   res = AstroTransferMexWrapper( 'function', ... )
%
% This file only provides the help text: the MEX file AstroTransferMexWrapper is built
% by CMake (run astro_build in the toolbox directory, or
% "cmake -S . -B build; cmake --build build" from a shell). Use the MATLAB
% class instead of calling the MEX file directly.
  error( 'Astro:mex', ['AstroTransferMexWrapper undefined: build the MEX files running ' ...
         '"astro_build" in the toolbox directory'] );
end

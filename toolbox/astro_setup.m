function astro_setup()
% ASTRO_SETUP  Add the folders of the Astro toolbox to the MATLAB path.
%
%   astro_setup
%
% Adds lib (classes Astro, AstroKepler, AstroDynamics, AstroRocket,
% AstroEnvironment, AstroSunAnalytic, AstroUnits, AstroTransfer), bin (the MEX
% files built by astro_build), examples and tests to the path. If the MEX files
% are not built yet run astro_build first.
%
% See also astro_build, run_all_tests.
  root = fileparts( mfilename( 'fullpath' ) );
  addpath( fullfile( root, 'lib' ) );
  addpath( fullfile( root, 'bin' ) );
  addpath( fullfile( root, 'examples' ) );
  addpath( fullfile( root, 'examples', 'mArrow3' ) );
  addpath( fullfile( root, 'tests' ) );
end

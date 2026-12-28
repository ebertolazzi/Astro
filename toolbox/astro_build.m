function astro_build( varargin )
% ASTRO_BUILD  Build the MEX files of the toolbox with CMake.
%
%   astro_build                    configure and build (Release)
%   astro_build( 'clean' )         remove the build directory first
%   astro_build( 'sources' )       regenerate toolbox/src first (needs the sibling
%                                  checkouts of Astro, UtilsLite, GenericContainer
%                                  and quarticRootsFlocke)
%
% It runs
%
%   cmake -S . -B build -DMatlab_ROOT_DIR=<matlabroot>
%   cmake --build build
%
% in the toolbox directory; the MEX files are written in toolbox/bin. CMake
% (>= 3.28) and a C++20 compiler must be installed.
%
% See also astro_setup.
  root  = fileparts( mfilename( 'fullpath' ) );
  build = fullfile( root, 'build' );
  if any( strcmp( varargin, 'clean' ) ) && isfolder( build )
    rmdir( build, 's' );
  end
  run_cmd( sprintf( 'cmake -S "%s" -B "%s" -DMatlab_ROOT_DIR="%s"', root, build, matlabroot ) );
  if any( strcmp( varargin, 'sources' ) )
    run_cmd( sprintf( 'cmake --build "%s" --target astro_toolbox_sources', build ) );
  end
  run_cmd( sprintf( 'cmake --build "%s" --target astro_toolbox_mex -j', build ) );
  astro_setup;
end

function run_cmd( cmd )
  fprintf( '%s\n', cmd );
  [status, out] = system( cmd );
  fprintf( '%s', out );
  if status ~= 0
    error( 'astro_build:failed', 'command failed (exit status %d)', status );
  end
end

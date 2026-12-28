function results = run_all_tests( varargin )
% RUN_ALL_TESTS  Run the test suite of the Astro toolbox (matlab.unittest).
%
%   results = run_all_tests
%   results = run_all_tests( 'Name', 'TestAstro' )   run only the classes matching
%
% The tests (toolbox/tests, classes Test*.m) cover every function of the MEX
% interface: Astro, AstroKepler, AstroDynamics, AstroRocket, AstroEnvironment,
% AstroSunAnalytic, AstroUnits and AstroTransfer. Build the MEX files first
% (astro_build, or rake toolbox / cmake). Returns the array of
% matlab.unittest.TestResult; use assertSuccess( results ) or
% all( [results.Passed] ) to check it.
%
% See also astro_setup, astro_build.
  astro_setup;
  import matlab.unittest.TestSuite
  folder = fullfile( fileparts( mfilename( 'fullpath' ) ), 'tests' );
  if nargin >= 2 && strcmp( varargin{1}, 'Name' )
    suite = TestSuite.fromFolder( folder, 'Name', ['*' varargin{2} '*'] );
  else
    suite = TestSuite.fromFolder( folder );
  end
  results = run( suite );
  fprintf( '\n%d tests: %d passed, %d failed, %d incomplete\n', ...
           numel( results ), nnz( [results.Passed] ), nnz( [results.Failed] ), nnz( [results.Incomplete] ) );
end

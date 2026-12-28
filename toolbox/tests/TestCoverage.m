classdef TestCoverage < matlab.unittest.TestCase
  % TESTCOVERAGE  Every public method of the MATLAB classes (and every constant
  % property) must be exercised by at least one test: the name has to appear in
  % the sources of the test classes. Also checks that all the classes and
  % methods have a help text (H1 line).

  properties (Constant)
    classes = { 'Astro', 'AstroKepler', 'AstroDynamics', 'AstroRocket', 'AstroTransfer', ...
                'AstroUnits', 'AstroEnvironment', 'AstroSunAnalytic' };
  end

  methods (Static)
    function names = public_members( cname )
      mc = meta.class.fromName( cname );
      names = {};
      for m = mc.MethodList'
        if strcmp( m.Access, 'public' ) && ~m.Hidden && strcmp( m.DefiningClass.Name, cname ) && ~strcmp( m.Name, 'delete' )
          names{end+1} = m.Name; %#ok<AGROW>
        end
      end
      for p = mc.PropertyList'
        if strcmp( p.GetAccess, 'public' ) && ~p.Hidden && strcmp( p.DefiningClass.Name, cname )
          names{end+1} = p.Name; %#ok<AGROW>
        end
      end
    end

    function txt = test_sources()
      here = fileparts( mfilename( 'fullpath' ) );
      files = dir( fullfile( here, 'Test*.m' ) );
      files = files( ~strcmp( {files.name}, 'TestCoverage.m' ) );
      txt = '';
      for k = 1:numel( files )
        txt = [txt, fileread( fullfile( here, files(k).name ) )]; %#ok<AGROW>
      end
    end
  end

  methods (Test)

    function all_members_are_tested( tc )
      txt = TestCoverage.test_sources();
      missing = {};
      for c = TestCoverage.classes
        for n = TestCoverage.public_members( c{1} )
          if ~constructor_name( c{1}, n{1} ) && isempty( regexp( txt, ['\<' n{1} '\>'], 'once' ) )
            missing{end+1} = [c{1} '.' n{1}]; %#ok<AGROW>
          end
        end
      end
      tc.verifyEmpty( missing, ['members without test: ' strjoin( missing, ', ' )] );
    end

    function all_mex_commands_are_wrapped( tc )
      % each MEX file must be reachable from a class: its name is used in lib/*.m
      here = fileparts( fileparts( mfilename( 'fullpath' ) ) );
      src = '';
      for f = dir( fullfile( here, 'lib', '*.m' ) )'
        src = [src, fileread( fullfile( f.folder, f.name ) )]; %#ok<AGROW>
      end
      for f = dir( fullfile( here, 'bin', '*MexWrapper.m' ) )'
        [~,n] = fileparts( f.name );
        tc.verifyTrue( contains( src, n ), [n ' is not used by any class'] );
        tc.verifyEqual( exist( n, 'file' ), 3, [n ' MEX file not built'] );
      end
    end

    function help_text( tc )
      for c = TestCoverage.classes
        h = help( c{1} );
        tc.verifyFalse( isempty( strtrim( h ) ), ['no help for ' c{1}] );
        for n = TestCoverage.public_members( c{1} )
          if strcmp( n{1}, c{1} ), continue; end
          h = help( [c{1} '.' n{1}] );
          tc.verifyFalse( isempty( strtrim( h ) ), ['no help for ' c{1} '.' n{1}] );
        end
      end
    end

  end

end

function r = constructor_name( c, n )
  r = strcmp( c, n );   % constructors are tested through their use
end

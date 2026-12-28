function lst = load_asteroids( fname, muS )
% LOAD_ASTEROIDS  Read a list of asteroids in the GTOC4/GTOC5 format.
%
%   lst = load_asteroids( fname, muS )
%
% fname: text file with two header lines and then one asteroid for each line:
% 'name' epoch(MJD) a(AU) e i(deg) LAN(deg) argperi(deg) M(deg). muS is the
% gravitational parameter of the Sun in the units of the problem (for example
% AstroUnits.muSun_UA3DAY2 for UA and days). lst is a cell array of Astro
% objects. See also load_asteroids2, Astro.
  fd = fopen( fname, 'r' );
  if fd < 0, error( 'load_asteroids:file', 'cannot open %s', fname ); end
  cleaner = onCleanup( @() fclose( fd ) );
  fgets( fd );  fgets( fd );   % skip the first 2 lines
  lst = {};
  while ~feof( fd )
    tline = fgets( fd );
    if ~ischar( tline ) || isempty( strtrim( tline ) ), continue; end
    ss   = split( tline, '''' );
    pars = textscan( ss{3}, '%f %f %f %f %f %f %f' );
    data = struct( 'name', ss{2}, 't0', pars{1}, 'muS', muS, 'a', pars{2}, 'e', pars{3}, ...
                   'i', pars{4}*(pi/180), 'Omega', pars{5}*(pi/180), 'omega', pars{6}*(pi/180), ...
                   'M0', pars{7}*(pi/180) );
    lst{end+1} = Astro( data ); %#ok<AGROW>
  end
end

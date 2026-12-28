function lst = load_asteroids2( fname, muS, nmax )
% LOAD_ASTEROIDS2  Read a list of asteroids in the GTOC12 format.
%
%   lst = load_asteroids2( fname, muS [, nmax] )
%
% fname: text file with one header line and then one asteroid for each line:
% ID epoch(MJD) a(AU) e i(deg) LAN(deg) argperi(deg) M(deg). muS is the
% gravitational parameter of the Sun in the units of the problem. Only the
% first nmax asteroids are read if nmax is given. lst is a cell array of
% Astro objects (the name is the ID). See also load_asteroids, Astro.
  fd = fopen( fname, 'r' );
  if fd < 0, error( 'load_asteroids2:file', 'cannot open %s', fname ); end
  cleaner = onCleanup( @() fclose( fd ) );
  if nargin > 2
    C = textscan( fd, '%f %f %f %f %f %f %f %f', nmax, 'HeaderLines', 1 );
  else
    C = textscan( fd, '%f %f %f %f %f %f %f %f', 'HeaderLines', 1 );
  end
  n   = numel( C{1} );
  lst = cell( 1, n );
  d2r = pi/180;
  for k = 1:n
    lst{k} = Astro( struct( 'name', sprintf( '%d', C{1}(k) ), 't0', C{2}(k), 'muS', muS, 'a', C{3}(k), 'e', C{4}(k), ...
                            'i', C{5}(k)*d2r, 'Omega', C{6}(k)*d2r, 'omega', C{7}(k)*d2r, 'M0', C{8}(k)*d2r ) );
  end
end

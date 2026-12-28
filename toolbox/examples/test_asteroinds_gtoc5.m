% TEST_ASTEROINDS_GTOC5  Orbits of the asteroids of the GTOC5 list.
%
% Part of the MATLAB toolbox of Astro (https://github.com/ebertolazzi/Astro).
% Run astro_setup first (adds lib, bin and examples to the path).

mu   = AstroUnits.muSun_UA3DAY2;
here = fileparts( mfilename( 'fullpath' ) );
lst  = load_asteroids( fullfile( here, 'asteroids', 'ast_ephem_gtoc5.txt' ), mu );

figure; hold on;
for k = 1:numel( lst )
  A = lst{k};
  if A.e_orbital() >= 1, continue; end
  tt = A.t0_orbital() + (0:A.period()/1000:A.period());
  [x,y,z] = A.position( tt );
  plot3( x, y, z );
end
axis equal; grid on; view( 3 );

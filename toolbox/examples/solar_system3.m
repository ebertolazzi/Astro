% SOLAR_SYSTEM3  Planets and the asteroids of the GTOC5 list.
%
% Part of the MATLAB toolbox of Astro (https://github.com/ebertolazzi/Astro).
% Run astro_setup first (adds lib, bin and examples to the path).

mu   = AstroUnits.muSun_UA3DAY2;
here = fileparts( mfilename( 'fullpath' ) );
lst  = load_asteroids( fullfile( here, 'asteroids', 'ast_ephem_gtoc5.txt' ), mu );
fprintf( '%d asteroids loaded\n', numel( lst ) );

figure; hold on;
for k = 1:numel( lst )
  A  = lst{k};
  if A.e_orbital() >= 1, continue; end
  tt = A.t0_orbital() + (0:A.period()/200:A.period());
  [x,y,z] = A.position( tt );
  plot3( x, y, z, 'Color', [0.7 0.7 0.7] );
end
P = solar_system_planets( mu );
for k = 1:numel( P )
  A  = P{k};
  tt = A.t0_orbital() + (0:A.period()/400:A.period());
  [x,y,z] = A.position( tt );
  plot3( x, y, z, 'LineWidth', 2 );
end
axis equal; grid on; view( 3 );
title( 'Planets and asteroids (GTOC5)' );

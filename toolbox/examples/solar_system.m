% SOLAR_SYSTEM  Orbits of the planets of the solar system.
%
% Part of the MATLAB toolbox of Astro (https://github.com/ebertolazzi/Astro).
% Run astro_setup first (adds lib, bin and examples to the path).

mu = AstroUnits.muSun_UA3DAY2;           % UA^3/day^2
[P,names] = solar_system_planets( mu );

figure; hold on;
for k = 1:numel( P )
  A  = P{k};
  tt = A.t0_orbital() + (0:A.period()/1000:A.period());
  [x,y,z] = A.position( tt );
  plot3( x, y, z, 'LineWidth', 1.5 );
  fprintf( '%-8s a = %9.5f UA  e = %.5f  period = %9.2f days\n', names{k}, A.a_orbital(), A.e_orbital(), A.period() );
end
plot3( 0, 0, 0, 'yo', 'MarkerFaceColor', 'y' );
legend( [names, {'Sun'}] );
axis equal; grid on; view( 3 );
xlabel( 'x [UA]' ); ylabel( 'y [UA]' ); zlabel( 'z [UA]' );
title( 'Planets of the solar system' );

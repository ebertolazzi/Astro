% TEST_DELTAV  Minimum DeltaV of a two-impulse transfer Earth - Mars.
%
% Part of the MATLAB toolbox of Astro (https://github.com/ebertolazzi/Astro).
% Run astro_setup first (adds lib, bin and examples to the path).

mu = AstroUnits.muSun_UA3DAY2;
[P,names] = solar_system_planets( mu );
Earth = P{3};  Mars = P{4};

[R1,V1] = Earth.position_and_velocity( 54000 );
[R2,V2] = Mars.position_and_velocity( 54300 );

[DV,DeltaV1,DeltaV2,extra] = AstroTransfer.minimum_DeltaV( mu, R1, V1, R2, V2 );
fprintf( '(1) |DV1|+|DV2| minimum: DV1 = %g  DV2 = %g  travel time = %g days (%.3f km/s)\n', ...
         DeltaV1, DeltaV2, extra.optimal_travel_time, AstroUnits.UA_by_DAY_to_km_by_s( DV ) );
[~,DeltaV1,DeltaV2] = AstroTransfer.minimum_DeltaV2( mu, R1, V1, R2, V2 );
fprintf( '(2) |DV1|^2+|DV2|^2 minimum: DV1 = %g  DV2 = %g\n', DeltaV1, DeltaV2 );

% global minima over the true longitudes of the two orbits
M = AstroTransfer.global_minimum_DeltaV( Earth, Mars, 60, 200 );
fprintf( 'global minima of the DeltaV (independent of the time):\n' );
for k = 1:numel( M.DV )
  fprintf( '  DV = %.5f UA/day at L_earth = %6.2f deg, L_mars = %6.2f deg\n', M.DV(k), ...
           AstroUnits.radiants_to_degrees( M.L_from(k) ), AstroUnits.radiants_to_degrees( M.L_to(k) ) );
end

figure; hold on;
for A = {Earth, Mars}
  tt = 54000 + (0:A{1}.period()/400:A{1}.period());
  [x,y,z] = A{1}.position( tt );
  plot3( x, y, z, 'LineWidth', 2 );
end
Tr = Astro();
Tr.setup_using_point_and_velocity( R1, extra.W1, mu, 54000 );
tt = linspace( 54000, 54000 + extra.optimal_travel_time, 200 );
[x,y,z] = Tr.position( tt );
plot3( x, y, z, 'r', 'LineWidth', 2 );
axis equal; grid on; view( 3 );
legend( 'Earth', 'Mars', 'transfer' );

% TEST_LAMBERMINDELTAV  Lambert transfers Earth - Mars: DeltaV as function of the time of flight.
%
% Part of the MATLAB toolbox of Astro (https://github.com/ebertolazzi/Astro).
% Run astro_setup first (adds lib, bin and examples to the path).

mu = AstroUnits.muSun_UA3DAY2;
[P,names] = solar_system_planets( mu );
Earth = P{3};  Mars = P{4};

t0 = 54000;
[R1,V1] = Earth.position_and_velocity( t0 );

tof = 100:5:700;                         % days
DV  = nan( size( tof ) );
for k = 1:numel( tof )
  [R2,V2] = Mars.position_and_velocity( t0 + tof(k) );
  [W1,W2,flag] = AstroTransfer.Lambert( R1, R2, tof(k), 0, mu );
  if flag == 1
    DV(k) = norm( V1 - W1 ) + norm( V2 - W2 );
  end
end
[DVmin,kmin] = min( DV );
fprintf( 'best Lambert transfer (zero revolutions): tof = %g days, DV = %g UA/day = %.3f km/s\n', ...
         tof(kmin), DVmin, AstroUnits.UA_by_DAY_to_km_by_s( DVmin ) );

% free time of flight: minimum of the DeltaV over all the conic arcs between the two states
best = Inf;
for k = 1:numel( tof )
  [R2,V2] = Mars.position_and_velocity( t0 + tof(k) );
  best = min( best, AstroTransfer.minimum_DeltaV( mu, R1, V1, R2, V2 ) );
end
fprintf( 'minimum DeltaV with free transfer time over the same arrivals: %g UA/day\n', best );

figure;
plot( tof, AstroUnits.UA_by_DAY_to_km_by_s( DV ), 'LineWidth', 2 );
xlabel( 'time of flight [days]' ); ylabel( 'DeltaV [km/s]' ); grid on;
title( 'Lambert transfers Earth to Mars' );

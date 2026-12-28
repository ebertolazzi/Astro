% TEST_ASTEROINDS_GTOC12_2  Minimum DeltaV transfer between two asteroids of the GTOC12 list.
%
% Part of the MATLAB toolbox of Astro (https://github.com/ebertolazzi/Astro).
% Run astro_setup first (adds lib, bin and examples to the path).

mu   = AstroUnits.muSun_UA3DAY2;
here = fileparts( mfilename( 'fullpath' ) );
lst  = load_asteroids2( fullfile( here, 'asteroids', 'GTOC12_Asteroids_Data.txt' ), mu, 200 );
A1 = lst{5};
A2 = lst{47};
fprintf( 'from asteroid %s to asteroid %s\n', A1.name(), A2.name() );

% best transfers in a window of 3 years (granularity of 30 days)
t_begin = 64328;  t_end = t_begin + 3*365.25;
trips = AstroTransfer.minimum_DeltaV_trips( 0, t_begin, t_end, 30, A1, A2, 0.05, 1, 10, 100 );
n = numel( trips.DeltaV );
fprintf( '%d trips found\n', n );
[~,idx] = sort( trips.DeltaV );
for k = idx(1:min( 5, n ))
  fprintf( 'departure MJD %9.2f arrival MJD %9.2f  DV1 = %.4f DV2 = %.4f UA/day (%.3f km/s)\n', ...
           trips.t_begin(k), trips.t_end(k), trips.DeltaV1(k), trips.DeltaV2(k), AstroUnits.UA_by_DAY_to_km_by_s( trips.DeltaV(k) ) );
end

figure; hold on;
for A = {A1, A2}
  tt = A{1}.t0_orbital() + (0:A{1}.period()/400:A{1}.period());
  [x,y,z] = A{1}.position( tt );
  plot3( x, y, z, 'LineWidth', 2 );
end
if n > 0
  k  = idx(1);
  Tr = Astro();
  Tr.setup_using_point_and_velocity( trips.P1(:,k), trips.W1(:,k), mu, trips.t_begin(k) );
  tt = linspace( trips.t_begin(k), trips.t_end(k), 200 );
  [x,y,z] = Tr.position( tt );
  plot3( x, y, z, 'r', 'LineWidth', 2 );
end
axis equal; grid on; view( 3 );
legend( A1.name(), A2.name(), 'transfer' );

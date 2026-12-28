classdef TestUnits < matlab.unittest.TestCase
  % TESTUNITS  Constants, conversions and angle helpers of AstroUnits.
  % Values from the literature (IAU/JPL) are written here independently.

  methods (Test)

    function constants_values( tc )
      U = AstroUnits;
      tc.verifyEqual( U.one_UA_to_km, 149597870.7, 'RelTol', 1e-9 );
      tc.verifyEqual( U.one_DAY_to_second, 86400 );
      tc.verifyEqual( U.one_km_to_UA, 1/U.one_UA_to_km, 'RelTol', 1e-15 );
      tc.verifyEqual( U.one_m_to_UA, 1/(1000*U.one_UA_to_km), 'RelTol', 1e-15 );
      tc.verifyEqual( U.one_second_to_DAY, 1/86400, 'RelTol', 1e-15 );
      tc.verifyEqual( U.gravity_kg_m_s2, 9.80665, 'RelTol', 1e-15 );
      tc.verifyEqual( U.muSun_km3s2, 1.32712440018e11, 'RelTol', 1e-9 );
      tc.verifyEqual( U.muSun_UA3DAY2, U.muSun_km3s2*U.km3s2_to_UA3DAY2, 'RelTol', 1e-14 );
      tc.verifyEqual( U.muSun_UA3DAY2, 2.959122082855911e-4, 'RelTol', 1e-9 );   % Gauss constant squared
      tc.verifyEqual( U.km3s2_to_UA3DAY2*U.UA3DAY2_to_km3s2, 1, 'AbsTol', 1e-15 );
      tc.verifyEqual( U.km3s2_to_UA3DAY2, 86400^2/U.one_UA_to_km^3, 'RelTol', 1e-14 );
      tc.verifyEqual( U.km3s2_to_km3DAY2, 86400^2 );
      tc.verifyEqual( U.radiusSun_UA, U.radiusSun_km/U.one_UA_to_km, 'RelTol', 1e-14 );
      tc.verifyEqual( U.radiusEarth_km, 6378.137, 'RelTol', 1e-6 );
      tc.verifyEqual( U.radiusEarth_UA, U.radiusEarth_km/U.one_UA_to_km, 'RelTol', 1e-14 );
      tc.verifyEqual( U.muEarth_km3s2, 398600.4418, 'RelTol', 1e-6 );
      tc.verifyEqual( U.muEarth_km3DAY2, U.muEarth_km3s2*86400^2, 'RelTol', 1e-14 );
      tc.verifyEqual( U.muEarth_UA3DAY2, U.muEarth_km3s2*U.km3s2_to_UA3DAY2, 'RelTol', 1e-14 );
      tc.verifyEqual( U.J2Earth, 1.08263e-3, 'RelTol', 1e-3 );
      tc.verifyEqual( U.radiusMoon_km, 1737.4, 'RelTol', 1e-3 );
      tc.verifyEqual( U.radiusMoon_UA, U.radiusMoon_km/U.one_UA_to_km, 'RelTol', 1e-14 );
      % Moon: mu = 4902.800 km^3/s^2
      tc.verifyEqual( U.muMoon_km3s2, 4902.8, 'RelTol', 1e-4 );
      tc.verifyEqual( U.muMoon_m3s2, U.muMoon_km3s2*1e9, 'RelTol', 1e-14 );
      tc.verifyEqual( U.muMoon_UA3DAY2, U.muMoon_km3s2*U.km3s2_to_UA3DAY2, 'RelTol', 1e-14 );
      tc.verifyEqual( U.J2000_JD, 2451545.0 );
      tc.verifyEqual( U.J2000_MJD, 51544.5 );
      tc.verifyEqual( U.massSun_kg, 1.98847e30, 'RelTol', 1e-3 );
      tc.verifyEqual( U.massEarth_kg, 5.9722e24, 'RelTol', 1e-3 );
      tc.verifyEqual( U.massMoon_kg, 7.342e22, 'RelTol', 1e-3 );
      % Newton = kg m/s^2 -> kg UA/day^2
      tc.verifyEqual( U.oneNewton_to_kg_UA_DAY2, U.one_m_to_UA*86400^2, 'RelTol', 1e-14 );
      tc.verifyEqual( U.gravity_kg_UA_DAY2, U.gravity_kg_m_s2*U.oneNewton_to_kg_UA_DAY2, 'RelTol', 1e-14 );
      % the Moon and the Earth are consistent with the masses: mu = G m
      G = 6.67430e-11;
      tc.verifyEqual( U.muEarth_km3s2*1e9, G*U.massEarth_kg, 'RelTol', 1e-3 );
      tc.verifyEqual( U.muMoon_m3s2, G*U.massMoon_kg, 'RelTol', 1e-3 );
    end

    function constants_struct_and_names( tc )
      S = AstroUnits.constants();
      names = AstroUnits.constant_names();
      tc.verifyClass( names, 'cell' );
      tc.verifyEqual( sort( fieldnames( S ) )', sort( names(:)' ) );
      tc.verifyEqual( numel( names ), 31 );
      mc = ?AstroUnits;
      props = {mc.PropertyList([mc.PropertyList.Constant]).Name};
      tc.verifyEqual( sort( props ), sort( names(:)' ) );
      for k = 1:numel( names )
        tc.verifyEqual( S.(names{k}), AstroUnits.(names{k}), names{k} );
      end
      tc.verifyError( @() AstroUnitsMexWrapper( 'constant', 'not_a_constant' ), 'Astro:error' );
    end

    function length_velocity_conversions( tc )
      x = [0 1 2.5 -3];
      tc.verifyEqual( AstroUnits.UA_to_km( x ), x*149597870.7, 'RelTol', 1e-9 );
      tc.verifyEqual( AstroUnits.UA_by_DAY_to_km_by_s( x ), x*149597870.7/86400, 'RelTol', 1e-9 );
      tc.verifyEqual( AstroUnits.UA_by_DAY2_to_km_by_s2( x ), x*149597870.7/86400^2, 'RelTol', 1e-9 );
      tc.verifyEqual( AstroUnits.UA_by_DAY3_to_km_by_s3( x ), x*149597870.7/86400^3, 'RelTol', 1e-9 );
      tc.verifySize( AstroUnits.UA_to_km( ones( 2, 3 ) ), [2 3] );
      % circular speed of the Earth: about 29.78 km/s
      v = AstroUnits.UA_by_DAY_to_km_by_s( sqrt( AstroUnits.muSun_UA3DAY2 ) );
      tc.verifyEqual( v, 29.78, 'RelTol', 1e-3 );
    end

    function angle_helpers( tc )
      d = [0 30 90 180 270 360 -45];
      tc.verifyEqual( AstroUnits.degrees_to_radiants( d ), d*pi/180, 'RelTol', 1e-15 );
      tc.verifyEqual( AstroUnits.radiants_to_degrees( d*pi/180 ), d, 'AbsTol', 1e-12 );
      a = [-7 -pi 0 1 3 2*pi 6.5 20];
      r = AstroUnits.angle_in_range( a );
      tc.verifyGreaterThanOrEqual( r, 0 );
      tc.verifyLessThanOrEqual( r, 2*pi );
      tc.verifyEqual( cos( r ), cos( a ), 'AbsTol', 1e-14 );
      tc.verifyEqual( sin( r ), sin( a ), 'AbsTol', 1e-14 );
      s = AstroUnits.angle_in_range_symm( a );
      tc.verifyGreaterThanOrEqual( s, -pi );
      tc.verifyLessThanOrEqual( s, pi );
      tc.verifyEqual( cos( s ), cos( a ), 'AbsTol', 1e-14 );
      tc.verifyEqual( sin( s ), sin( a ), 'AbsTol', 1e-14 );
      tc.verifyEqual( AstroUnits.angle_in_range( 1 ), 1 );
      tc.verifyEqual( AstroUnits.angle_in_range_symm( 1 ), 1 );
    end

  end

end

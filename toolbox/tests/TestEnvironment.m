classdef TestEnvironment < matlab.unittest.TestCase
  % TESTENVIRONMENT  AstroEnvironment (J2, drag, Julian dates, dipole field,
  % J2000 elements) and AstroSunAnalytic. References are closed formulas coded
  % in MATLAB and values of the Astronomical Almanac / Meeus.

  methods (Static)
    function [a_r,a_t,a_h] = j2_rtn( P, V, mu, J2, R, mean_inplane )
      r = norm( P );  rh = P/r;  hh = cross( P, V );  hh = hh/norm( hh );  th = cross( hh, rh );
      eps_ = 1.5*J2*mu*R^2/r^4;
      a_r = -eps_*(1 - 3*rh(3)^2);
      a_t = -eps_*2*rh(3)*th(3);
      a_h = -eps_*2*rh(3)*hh(3);
      if mean_inplane
        a_r = a_r + eps_*1.5*(th(3)^2 - rh(3)^2);
        a_t = 0;
      end
    end
  end

  methods (Test)

    % ---------------------------------------------------------- environment
    function constructors_and_properties( tc )
      e0 = AstroEnvironment();
      tc.verifyEqual( e0.to_struct(), struct( 'j2', 0, 'planet_radius', 0, 'drag', 0, 'drag_radius', 1, ...
                                              'scale_height', 1, 'planet_rate', 0, 'j2_mean_inplane', false ) );
      e1 = AstroEnvironment( 'j2', 1e-3, 'planet_radius', 6378, 'planet_rate', 7.29e-5 );
      tc.verifyEqual( [e1.j2 e1.planet_radius e1.planet_rate], [1e-3 6378 7.29e-5] );
      S = e1.to_struct();  S.drag = 2;
      e2 = AstroEnvironment( S );
      tc.verifyEqual( e2.drag, 2 );
      tc.verifyEqual( e2.j2, 1e-3 );
      e2.j2_mean_inplane = true;
      tc.verifyTrue( e2.to_struct().j2_mean_inplane );
      % handle semantics
      e3 = e1;  e3.j2 = 5;
      tc.verifyEqual( e1.j2, 5 );
      tc.verifyError( @() AstroEnvironment( 'j2' ), 'AstroEnvironment:constructor' );
    end

    function j2_acceleration( tc )
      mu = AstroUnits.muEarth_km3s2;  R = AstroUnits.radiusEarth_km;  J2 = AstroUnits.J2Earth;
      env = AstroEnvironment( 'j2', J2, 'planet_radius', R );
      K = AstroKepler.make_keplerian( 7500, 0.01, 0.9, 0.4, 0.7 );
      for th = [0.2 1.4 3 5]
        [P,V] = AstroKepler.Keplerian_to_point_and_velocity( K, th, mu );
        [ar,at,ah] = TestEnvironment.j2_rtn( P, V, mu, J2, R, false );
        Trtn = env.acceleration_rtn( P, V, mu );
        tc.verifyEqual( Trtn, [ar; at; ah], 'RelTol', 1e-12, 'AbsTol', 1e-20 );
        A = env.acceleration( P, V, mu );
        tc.verifyEqual( A, AstroKepler.point_and_velocity_Trtn_to_Txyz( P, V, Trtn ), 'RelTol', 1e-12, 'AbsTol', 1e-20 );
      end
      % equatorial orbit: radial acceleration only, -eps (r_z = 0)
      [P,V] = AstroKepler.Keplerian_to_point_and_velocity( AstroKepler.make_keplerian( 7500, 0.01, 0, 0, 0 ), 1, mu );
      Tr = env.acceleration_rtn( P, V, mu );
      tc.verifyEqual( Tr, [-1.5*J2*mu*R^2/norm( P )^4; 0; 0], 'RelTol', 1e-12, 'AbsTol', 1e-20 );
      % J2 = 0 and drag = 0: no perturbation
      tc.verifyEqual( AstroEnvironment().acceleration( P, V, mu ), [0;0;0] );
    end

    function j2_mean_inplane( tc )
      mu = AstroUnits.muEarth_km3s2;  R = AstroUnits.radiusEarth_km;  J2 = AstroUnits.J2Earth;
      env = AstroEnvironment( 'j2', J2, 'planet_radius', R, 'j2_mean_inplane', true );
      [P,V] = AstroKepler.Keplerian_to_point_and_velocity( AstroKepler.make_keplerian( 7500, 0.01, 0.9, 0.4, 0.7 ), 1.1, mu );
      [ar,at,ah] = TestEnvironment.j2_rtn( P, V, mu, J2, R, true );
      tc.verifyEqual( env.acceleration_rtn( P, V, mu ), [ar; at; ah], 'RelTol', 1e-12, 'AbsTol', 1e-20 );
    end

    function drag_acceleration( tc )
      mu = AstroUnits.muEarth_km3s2;  R = AstroUnits.radiusEarth_km;
      env = AstroEnvironment( 'drag', 1e-3, 'drag_radius', R + 400, 'scale_height', 60, 'planet_rate', 7.2921159e-5 );
      [P,V] = AstroKepler.Keplerian_to_point_and_velocity( AstroKepler.make_keplerian( R + 450, 0.001, 0.9, 0.4, 0.7 ), 1.1, mu );
      vr = V - 7.2921159e-5*cross( [0;0;1], P );
      r = norm( P );
      aref = -0.5*1e-3*exp( -(r - (R + 400))/60 )*norm( vr )*vr;
      tc.verifyEqual( env.acceleration( P, V, mu ), aref, 'RelTol', 1e-12, 'AbsTol', 1e-25 );
      % opposite to the relative velocity
      tc.verifyEqual( dot( aref, vr ) < 0, true );
      % J2 and drag add up
      envj = AstroEnvironment( 'j2', AstroUnits.J2Earth, 'planet_radius', R );
      env2 = AstroEnvironment( 'j2', AstroUnits.J2Earth, 'planet_radius', R, 'drag', 1e-3, 'drag_radius', R + 400, ...
                               'scale_height', 60, 'planet_rate', 7.2921159e-5 );
      tc.verifyEqual( env2.acceleration( P, V, mu ), envj.acceleration( P, V, mu ) + aref, 'RelTol', 1e-12, 'AbsTol', 1e-25 );
      % vectorised states
      Ps = [P, 1.01*P];  Vs = [V, V];
      A = env.acceleration( Ps, Vs, mu );
      tc.verifySize( A, [3 2] );
      tc.verifyEqual( A(:,1), env.acceleration( P, V, mu ) );
      tc.verifySize( env.acceleration_rtn( Ps, Vs, mu ), [3 2] );
    end

    % ------------------------------------------------------------ Julian dates
    function julian_dates( tc )
      E = AstroEnvironment;
      tc.verifyEqual( E.julian_date( 2000, 1, 1.5 ), AstroUnits.J2000_JD );
      tc.verifyEqual( AstroEnvironment.julian_date( 1957, 10, 4 ), 2436115.5 );   % Sputnik
      tc.verifyEqual( AstroEnvironment.julian_date( 2000, 1, 1 ), 2451544.5 );
      % Meeus, Astronomical Algorithms, chapter 7
      tc.verifyEqual( AstroEnvironment.julian_date( 1987, 1, 27 ), 2446822.5 );
      tc.verifyEqual( AstroEnvironment.julian_date( 1987, 6, 19.5 ), 2446966.0 );
      tc.verifyEqual( AstroEnvironment.julian_date( 1988, 6, 19.5 ), 2447332.0 );
      tc.verifyEqual( AstroEnvironment.julian_date( 1900, 1, 1 ), 2415020.5 );
      tc.verifyEqual( AstroEnvironment.julian_date( 1970, 1, 1 ), 2440587.5 );
      tc.verifyEqual( AstroEnvironment.julian_date( 1582, 10, 15 ), 2299160.5 );
      tc.verifyEqual( AstroEnvironment.modified_julian_date( 1858, 11, 17 ), 0 );
      tc.verifyEqual( AstroEnvironment.modified_julian_date( 2000, 1, 1.5 ), AstroUnits.J2000_MJD );
      % leap years
      tc.verifyEqual( diff( AstroEnvironment.julian_date( 2000, 2:3, [28 1] ) ), 2 );  % 2000 is leap (28 Feb -> 1 Mar)
      tc.verifyEqual( AstroEnvironment.julian_date( 1900, 3, 1 ) - AstroEnvironment.julian_date( 1900, 2, 28 ), 1 );
      tc.verifyEqual( AstroEnvironment.julian_date( 2001, 1, 1 ) - AstroEnvironment.julian_date( 2000, 1, 1 ), 366 );
      % arrays
      JD = AstroEnvironment.julian_date( [1970 2000], [1 1], [1 1.5] );
      tc.verifyEqual( JD, [2440587.5 2451545] );
      tc.verifyEqual( AstroEnvironment.modified_julian_date( [1858 2000], [11 1], [17 1.5] ), [0 51544.5] );
    end

    function julian_date_inverse( tc )
      [y,m,d] = AstroEnvironment.JD_to_date( 2436116.31 );
      tc.verifyEqual( [y m d], [1957 10 4] );
      [y,m,d] = AstroEnvironment.JD_to_date( AstroUnits.J2000_JD );
      tc.verifyEqual( [y m d], [2000 1 1] );
      [y,m,d] = AstroEnvironment.JD_to_date( 2460000.5 );
      tc.verifyEqual( [y m d], [2023 2 25] );
      [y,m,d] = AstroEnvironment.MJD_to_date( 0 );
      tc.verifyEqual( [y m d], [1858 11 17] );
      [y,m,d] = AstroEnvironment.MJD_to_date( 51544.0 );
      tc.verifyEqual( [y m d], [2000 1 1] );
      % round trip over 2 years, compared with MATLAB datenum
      jd = 2451544.5 + (0:730) + 0.3;
      [y,m,d] = AstroEnvironment.JD_to_date( jd );
      tc.verifyEqual( AstroEnvironment.julian_date( y, m, d ), floor( jd - 0.5 ) + 0.5 );
      dn = datenum( y, m, d );
      tc.verifyEqual( diff( dn ), ones( 1, 730 ) );
      tc.verifyEqual( dn(1), datenum( 2000, 1, 1 ) );
    end

    % ----------------------------------------------------------------- dipole
    function dipole_field( tc )
      m = [0; 0; AstroEnvironment.EarthMagneticMoment_Tm3];
      tc.verifyEqual( m(3), 7.96e15, 'RelTol', 1e-2 );
      for X = { [7000; 0; 0], [0; 7000; 0], [0; 0; 7000], [3000; -2000; 5000], [1e4 7000; 0 0; 0 3000] }
        Rk = X{1};
        B = AstroEnvironment.earth_magnetic_field_dipole( Rk );
        tc.verifySize( B, size( Rk ) );
        for c = 1:size( Rk, 2 )
          r = Rk(:,c)*1e3;  rn = norm( r );  rh = r/rn;
          Tref = (3*rh*(m'*rh) - m)/rn^3;       % tesla
          tc.verifyEqual( B(:,c), Tref*1e9, 'RelTol', 1e-12 );     % nT
        end
      end
      % equatorial field at 7000 km: -m/r^3, about -23200 nT
      tc.verifyEqual( AstroEnvironment.earth_magnetic_field_dipole( [7000;0;0] ), [0;0;-m(3)/(7e6)^3*1e9], 'RelTol', 1e-12 );
      % polar field is twice and opposite
      Bp = AstroEnvironment.earth_magnetic_field_dipole( [0;0;7000] );
      tc.verifyEqual( Bp(3), 2*m(3)/(7e6)^3*1e9, 'RelTol', 1e-12 );
      % decays as 1/r^3
      B1 = AstroEnvironment.earth_magnetic_field_dipole( [7000;0;0] );
      B2 = AstroEnvironment.earth_magnetic_field_dipole( [14000;0;0] );
      tc.verifyEqual( B1(3)/B2(3), 8, 'RelTol', 1e-12 );
      % zero at the origin
      tc.verifyEqual( AstroEnvironment.earth_magnetic_field_dipole( [0;0;0] ), [0;0;0] );
    end

    % ------------------------------------------------------- J2000 elements
    function elements_J2000( tc )
      d2r = pi/180;
      KE = AstroEnvironment.earth_keplerian_J2000();
      tc.verifyEqual( fieldnames( KE )', {'a','e','i','Omega','omega'} );
      tc.verifyEqual( KE.a, 1.00000011, 'RelTol', 1e-15 );
      tc.verifyEqual( KE.e, 0.01671022, 'RelTol', 1e-15 );
      tc.verifyEqual( KE.i, 0.00005*d2r, 'RelTol', 1e-13 );
      tc.verifyEqual( KE.Omega, -11.26064*d2r, 'RelTol', 1e-13 );
      tc.verifyEqual( KE.omega, 114.20783*d2r, 'RelTol', 1e-13 );
      tc.verifyEqual( AstroEnvironment.Earth_M0_J2000_deg, 357.51716, 'RelTol', 1e-14 );
      % Earth period: 365.25 days
      tc.verifyEqual( 2*pi*sqrt( KE.a^3/AstroUnits.muSun_UA3DAY2 ), 365.25, 'RelTol', 2e-4 );
      KM = AstroEnvironment.moon_keplerian_J2000();
      tc.verifyEqual( AstroUnits.UA_to_km( KM.a ), 384400, 'RelTol', 2e-4 );
      tc.verifyEqual( KM.e, 0.0549006, 'RelTol', 1e-14 );
      tc.verifyEqual( KM.i, 5.145396*d2r, 'RelTol', 1e-13 );
      tc.verifyEqual( KM.Omega, 125.1228*d2r, 'RelTol', 1e-13 );
      tc.verifyEqual( KM.omega, 318.0634*d2r, 'RelTol', 1e-13 );
      tc.verifyEqual( AstroEnvironment.Moon_M0_J2000_deg, 134.96340251, 'RelTol', 1e-14 );
      % Moon sidereal period: 27.32 days
      tc.verifyEqual( 2*pi*sqrt( KM.a^3/(AstroUnits.muEarth_UA3DAY2 + AstroUnits.muMoon_UA3DAY2) ), 27.32, 'RelTol', 2e-3 );
      tc.verifyTrue( logical( AstroKepler.keplerian_sanity_check( KE ) ) );
      tc.verifyTrue( logical( AstroKepler.keplerian_sanity_check( KM ) ) );
      % and they define a valid orbit
      A = Astro( 'Earth' );
      A.setup_Keplerian( 'Earth', AstroUnits.J2000_MJD, KE.a, KE.e, KE.Omega, KE.omega, KE.i, ...
                         AstroUnits.degrees_to_radiants( AstroEnvironment.Earth_M0_J2000_deg ), AstroUnits.muSun_UA3DAY2 );
      tc.verifyTrue( A.check_for_consistency() );
      tc.verifyEqual( A.period(), 365.25, 'RelTol', 2e-4 );
    end

    % ----------------------------------------------------------- Sun direction
    function sun_direction( tc )
      S = AstroSunAnalytic( 0, 86400 );
      tc.verifyEqual( S.epoch_days(), 0 );
      tc.verifyEqual( S.time_unit(), 86400 );
      eps_ = 23.439*pi/180;
      % equinoxes and solstices of 2000 (Astronomical Almanac), time in days from J2000
      ev = { AstroEnvironment.julian_date( 2000, 3, 20 ) + (7 + 35/60)/24,   [1; 0; 0];
             AstroEnvironment.julian_date( 2000, 6, 21 ) + (1 + 48/60)/24,   [0; cos( eps_ ); sin( eps_ )];
             AstroEnvironment.julian_date( 2000, 9, 22 ) + (17 + 27/60)/24,  [-1; 0; 0];
             AstroEnvironment.julian_date( 2000, 12, 21 ) + (13 + 37/60)/24, [0; -cos( eps_ ); -sin( eps_ )] };
      for k = 1:size( ev, 1 )
        s = S.direction( ev{k,1} - AstroUnits.J2000_JD );
        tc.verifyLessThan( acosd( min( 1, dot( s, ev{k,2} ) ) ), 0.012 );
      end
      % formula of the Astronomical Almanac
      d = [-3000 -10 0 500 12345];
      s = S.direction( d );
      tc.verifySize( s, [3 numel( d )] );
      Lm = 280.460 + 0.9856474*d;  g = 357.528 + 0.9856003*d;
      lam = (Lm + 1.915*sind( g ) + 0.020*sind( 2*g ))*pi/180;
      ep = (23.439 - 0.0000004*d)*pi/180;
      tc.verifyEqual( s, [cos( lam ); cos( ep ).*sin( lam ); sin( ep ).*sin( lam )], 'AbsTol', 1e-13 );
      tc.verifyEqual( sqrt( sum( s.^2 ) ), ones( 1, numel( d ) ), 'AbsTol', 1e-15 );
    end

    function sun_rate_and_time_unit( tc )
      S = AstroSunAnalytic( 0, 86400 );
      t = [-2000 0 321.5 9000];
      h = 1e-3;
      fd = (S.direction( t + h ) - S.direction( t - h ))/(2*h);
      tc.verifyEqual( S.rate( t ), fd, 'RelTol', 1e-6, 'AbsTol', 1e-12 );
      dS = S.rate( t );
      s = S.direction( t );
      tc.verifyEqual( dot( s, dS ), zeros( 1, 4 ), 'AbsTol', 1e-15 );
      tc.verifyEqual( sqrt( sum( dS.^2 ) )*180/pi, 0.986*ones( 1, 4 ), 'RelTol', 0.05 );   % about 0.986 deg/day
      % epoch and time unit
      Sb = AstroSunAnalytic( 1000, 3600 );       % time in hours, epoch 1000 days after J2000
      tt = [-3000 0 12.5 45000];
      tc.verifyEqual( Sb.direction( tt ), S.direction( 1000 + tt/24 ), 'AbsTol', 1e-13 );
      tc.verifyEqual( Sb.rate( tt ), S.rate( 1000 + tt/24 )/24, 'AbsTol', 1e-13 );
      % copy is independent and equal
      C = Sb.copy();
      tc.verifyEqual( C.epoch_days(), 1000 );
      tc.verifyEqual( C.direction( 5 ), Sb.direction( 5 ) );
      clear C Sb;
    end

  end

end

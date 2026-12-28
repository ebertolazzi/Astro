classdef TestAstro < matlab.unittest.TestCase
  % TESTASTRO  Tests of the class Astro: setup, elements, anomalies, Cartesian
  % state, frames, gradients and Jacobians. The state is compared with an
  % independent Kepler solver written in MATLAB (AstroTestHelpers).

  properties
    S      % elliptic data
    A      % elliptic orbit
    H      % hyperbolic data
    AH     % hyperbolic orbit
    mu
    t      % test times
  end

  methods (TestMethodSetup)
    function build( tc )
      tc.mu = AstroTestHelpers.mu();
      tc.S  = AstroTestHelpers.elliptic();
      tc.A  = AstroTestHelpers.make_astro( tc.S );
      tc.H  = AstroTestHelpers.hyperbolic();
      tc.AH = AstroTestHelpers.make_astro( tc.H );
      tc.t  = tc.S.t0 + [ -100 -3 0 17 123 400 900 ];
    end
  end

  methods (Test)

    % ------------------------------------------------------------- life cycle
    function constructor_name_copy( tc )
      B = Astro( 'Venus' );
      tc.verifyEqual( B.name(), 'Venus' );
      tc.verifyEqual( Astro().name(), 'noname' );
      tc.verifyClass( B.obj_handle(), 'uint64' );
      B.setup_Keplerian( tc.S );
      C = B.copy();
      tc.verifyEqual( C.position( 54100 ), B.position( 54100 ) );
      C.make_retrograde();  % does not touch B
      tc.verifyFalse( B.retrograde() );
      tc.verifyTrue( C.retrograde() );
      D = Astro( tc.S );    % constructor with a struct
      tc.verifyEqual( D.a_orbital(), tc.S.a );
      clear B C D;
      tc.verifyError( @() Astro( 1, 2 ), 'Astro:constructor' );
    end

    function info_text( tc )
      txt = tc.A.info();
      tc.verifyTrue( contains( txt, 'Test' ) );
      tc.verifyTrue( contains( txt, 'Keplerian' ) );
      out = evalc( 'tc.A.print_info()' );
      tc.verifyTrue( contains( out, 'Mdot' ) );
    end

    function mex_errors( tc )
      tc.verifyError( @() AstroMexWrapper( 'no_such_command' ), 'Astro:error' );
      tc.verifyError( @() tc.A.position( 'a' ), 'Astro:error' );
      tc.verifyError( @() tc.A.mean_anomaly_to_E( 1, 7 ), 'Astro:error' );
    end

    % ----------------------------------------------------------------- setup
    function setup_Keplerian_variants( tc )
      S = tc.S;
      B = Astro();
      B.setup_Keplerian( S.name, S.t0, S.a, S.e, S.Omega, S.omega, S.i, S.M0, S.muS );
      C = Astro();  C.setup_Keplerian( S );
      D = Astro();  D.setup( S );
      for X = {B, C, D}
        x = X{1};
        tc.verifyEqual( x.get_K(), rmfield( rmfield( rmfield( S, 'name' ), 't0' ), {'M0','muS'} ), 'AbsTol', 1e-15 );
        tc.verifyEqual( x.t0_orbital(), S.t0 );
        tc.verifyEqual( x.M0_orbital(), S.M0 );
        tc.verifyEqual( x.M0(), S.M0 );
        tc.verifyEqual( x.get_muS(), S.muS );
        tc.verifyEqual( x.muS(), S.muS );
        tc.verifyEqual( x.name(), S.name );
        tc.verifyTrue( x.check_for_consistency() );
      end
      tc.verifyError( @() B.setup_Keplerian( 'x', 1 ), 'Astro:error' );
    end

    function elements_accessors( tc )
      A = tc.A;  S = tc.S;
      [e,a,i,Om,om] = A.get_Keplerian_orbital();
      tc.verifyEqual( [e a i Om om], [S.e S.a S.i S.Omega S.omega], 'AbsTol', 1e-15 );
      tc.verifyEqual( [A.a_orbital A.e_orbital A.i_orbital A.Omega_orbital A.omega_orbital], [a e i Om om] .* 0 + [S.a S.e S.i S.Omega S.omega] );
      [p,f,g,h,k] = A.get_Equinoctial_orbital();
      EQ = A.get_EQ();
      tc.verifyEqual( [p f g h k], [EQ.p EQ.f EQ.g EQ.h EQ.k] );
      tc.verifyEqual( [A.p_orbital A.f_orbital A.g_orbital A.h_orbital A.k_orbital], [p f g h k] );
      % closed forms of the equinoctial elements (prograde)
      tc.verifyEqual( p, S.a*(1 - S.e^2), 'RelTol', 1e-14 );
      tc.verifyEqual( f, S.e*cos( S.omega + S.Omega ), 'RelTol', 1e-13 );
      tc.verifyEqual( g, S.e*sin( S.omega + S.Omega ), 'RelTol', 1e-13 );
      tc.verifyEqual( h, tan( S.i/2 )*cos( S.Omega ), 'RelTol', 1e-13 );
      tc.verifyEqual( k, tan( S.i/2 )*sin( S.Omega ), 'RelTol', 1e-13 );
      tc.verifyFalse( A.retrograde() );
    end

    function setup_Equinoctial_variants( tc )
      D = AstroTestHelpers.eq_data( tc.A );
      B = Astro();
      B.setup_Equinoctial( D.name, D.t0, D.p, D.f, D.g, D.h, D.k, D.retrograde, D.L, D.muS );
      C = Astro();  C.setup_Equinoctial( D );
      D0 = rmfield( D, 'L' );  D0.L0 = D.L;      % the field L0 is also accepted
      E = Astro();  E.setup_Equinoctial( D0 );
      F = Astro();  F.setup( D );
      for X = {B, C, E, F}
        x = X{1};
        tc.verifyEqual( x.get_K(), tc.A.get_K(), 'AbsTol', 1e-13 );
        tc.verifyEqual( x.M0_orbital(), tc.S.M0, 'AbsTol', 1e-12 );
        tc.verifyEqual( x.L0_orbital(), tc.A.L0_orbital(), 'AbsTol', 1e-15 );
        tc.verifyEqual( x.position( 54123 ), tc.A.position( 54123 ), 'AbsTol', 1e-13 );
      end
    end

    function setup_from_state( tc )
      P = [0.8; 0.4; 0.1];  V = [-0.007; 0.011; 0.002];
      B = Astro( 'pv' );
      B.setup_using_point_and_velocity( P, V, tc.mu, 54000 );
      tc.verifyEqual( B.position( 54000 ), P, 'AbsTol', 1e-14 );
      tc.verifyEqual( B.velocity( 54000 ), V, 'AbsTol', 1e-14 );
      C = Astro();
      C.setup_using_point_and_velocity( 'named', P, V, tc.mu, 54000 );
      tc.verifyEqual( C.name(), 'named' );
      tc.verifyEqual( C.position( 54010 ), B.position( 54010 ), 'AbsTol', 1e-14 );
      D = Astro();
      D.setup_PV( 'old', P, V, 54000, tc.mu );
      tc.verifyEqual( D.velocity( 54010 ), B.velocity( 54010 ), 'AbsTol', 1e-14 );
      [P1,V1] = D.get_PV( 54000 );
      tc.verifyEqual( [P1 V1], [P V], 'AbsTol', 1e-14 );
      % energy of the state: -mu/(2a) = |V|^2/2 - mu/|P|
      tc.verifyEqual( B.orbit_energy(), norm( V )^2/2 - tc.mu/norm( P ), 'RelTol', 1e-12 );
    end

    function retrograde_representation( tc )
      B = AstroTestHelpers.make_astro( AstroTestHelpers.retrograde() );
      tc.verifyTrue( B.retrograde() );   % i > pi/2 selects the retrograde representation
      P = B.position( tc.t );  V = B.velocity( tc.t );
      B.make_not_retrograde();
      tc.verifyFalse( B.retrograde() );
      tc.verifyEqual( B.position( tc.t ), P, 'AbsTol', 1e-12 );
      tc.verifyEqual( B.velocity( tc.t ), V, 'AbsTol', 1e-14 );
      % h^2+k^2 > 1 in the direct representation of an orbit with i > pi/2
      tc.verifyFalse( B.check_for_consistency() );
      B.make_retrograde();
      tc.verifyTrue( B.retrograde() );
      tc.verifyTrue( B.check_for_consistency() );
      tc.verifyEqual( B.position( tc.t ), P, 'AbsTol', 1e-12 );
      % the retrograde orbit is clockwise: angular momentum with negative z component
      Hz = P(1,:).*V(2,:) - P(2,:).*V(1,:);
      tc.verifyLessThan( Hz, 0 );
    end

    % ------------------------------------------------------ Cartesian state
    function position_velocity_reference( tc )
      for X = {tc.S, tc.H}
        D = X{1};  B = AstroTestHelpers.make_astro( D );
        n = sqrt( D.muS/abs( D.a )^3 );
        tt = D.t0 + [ -3 0 17 123 400 ];  if D.e > 1, tt = D.t0 + [ -30 0 17 100 300 ]; end
        P = B.position( tt );  V = B.velocity( tt );
        for k = 1:numel( tt )
          [Pr,Vr] = AstroTestHelpers.ref_state( D, D.M0 + n*(tt(k) - D.t0), D.muS );
          tc.verifyEqual( P(:,k), Pr, 'AbsTol', 1e-12, 'position' );
          tc.verifyEqual( V(:,k), Vr, 'AbsTol', 1e-14, 'velocity' );
        end
      end
    end

    function derivatives_of_the_motion( tc )
      A = tc.A;  mu = tc.mu;
      for tt = tc.t
        P = A.position( tt );  V = A.velocity( tt );  Ac = A.acceleration( tt );  J = A.jerk( tt );
        h = 1e-3;
        tc.verifyEqual( V, (A.position( tt + h ) - A.position( tt - h ))/(2*h), 'RelTol', 1e-6, 'AbsTol', 1e-10 );
        % the "acceleration" is the derivative of the velocity: Newton law
        tc.verifyEqual( Ac, -mu*P/norm( P )^3, 'RelTol', 1e-11, 'AbsTol', 1e-15 );
        tc.verifyEqual( Ac, (A.velocity( tt + h ) - A.velocity( tt - h ))/(2*h), 'RelTol', 1e-6, 'AbsTol', 1e-12 );
        tc.verifyEqual( J, (A.acceleration( tt + h ) - A.acceleration( tt - h ))/(2*h), 'RelTol', 1e-6, 'AbsTol', 1e-14 );
      end
    end

    function state_shapes_and_components( tc )
      A = tc.A;
      P = A.position( tc.t );
      tc.verifySize( P, [3 numel( tc.t )] );
      [x,y,z] = A.position( tc.t );
      tc.verifyEqual( [x;y;z], P );
      tc.verifyEqual( A.position( tc.t' ), P );      % column time: still 3 x N
      M = A.position( tc.t );
      tc.verifyEqual( [A.x_position( tc.t ); A.y_position( tc.t ); A.z_position( tc.t )], M, 'AbsTol', 1e-14 );
      M = A.velocity( tc.t );
      tc.verifyEqual( [A.x_velocity( tc.t ); A.y_velocity( tc.t ); A.z_velocity( tc.t )], M, 'AbsTol', 1e-14 );
      M = A.acceleration( tc.t );
      tc.verifyEqual( [A.x_acceleration( tc.t ); A.y_acceleration( tc.t ); A.z_acceleration( tc.t )], M, 'AbsTol', 1e-14 );
      M = A.jerk( tc.t );
      tc.verifyEqual( [A.x_jerk( tc.t ); A.y_jerk( tc.t ); A.z_jerk( tc.t )], M, 'AbsTol', 1e-14 );
      % scalar function with array argument keeps the shape
      tc.verifySize( A.radius( [1 2 3; 4 5 6] + 54000 ), [2 3] );
      [P2,V2] = A.position_and_velocity( tc.t );
      tc.verifyEqual( P2, P, 'AbsTol', 1e-14 );
      tc.verifyEqual( V2, A.velocity( tc.t ), 'AbsTol', 1e-14 );
    end

    function by_L_functions( tc )
      A = tc.A;
      L = A.L_orbital( tc.t );
      tc.verifyEqual( A.position_by_L( L ), A.position( tc.t ), 'AbsTol', 1e-12 );
      tc.verifyEqual( A.velocity_by_L( L ), A.velocity( tc.t ), 'AbsTol', 1e-14 );
      [x,y,z] = A.position_by_L( L );
      tc.verifyEqual( [x;y;z], A.position_by_L( L ) );
      [x,y,z] = A.velocity_by_L( L );
      tc.verifyEqual( [x;y;z], A.velocity_by_L( L ) );
      tc.verifyEqual( A.radius_by_L( L ), A.radius( tc.t ), 'RelTol', 1e-13 );
      tc.verifyEqual( A.absolute_velocity_by_angle( L ), A.absolute_velocity( tc.t ), 'RelTol', 1e-13 );
    end

    function radius_and_speed( tc )
      for B = { tc.A, tc.AH }
        A = B{1};  tt = A.t0_orbital() + [ 0 10 50 100 ];
        P = A.position( tt );  V = A.velocity( tt );
        tc.verifyEqual( A.radius( tt ), sqrt( sum( P.^2 ) ), 'RelTol', 1e-13 );
        tc.verifyEqual( A.absolute_velocity( tt ), sqrt( sum( V.^2 ) ), 'RelTol', 1e-13 );
        % vis-viva
        mu = A.get_muS();
        tc.verifyEqual( A.absolute_velocity( tt ).^2, mu*(2./A.radius( tt ) - 1/A.a_orbital()), 'RelTol', 1e-12 );
        tc.verifyEqual( A.orbit_energy(), -mu/(2*A.a_orbital()), 'RelTol', 1e-13 );
      end
      tc.verifyEqual( A.radius( 54000 ), norm( A.position( 54000 ) ), 'RelTol', 1e-13 );
    end

    function derivatives_of_radius_by_L( tc )
      A = tc.A;  L = [0.3 1.2 3 5];  h = 1e-5;
      tc.verifyEqual( A.radius_by_L_D( L ), (A.radius_by_L( L + h ) - A.radius_by_L( L - h ))/(2*h), 'RelTol', 1e-7 );
      tc.verifyEqual( A.radius_by_L_DD( L ), (A.radius_by_L_D( L + h ) - A.radius_by_L_D( L - h ))/(2*h), 'RelTol', 1e-6, 'AbsTol', 1e-8 );
    end

    % ------------------------------------------------------------ orbit data
    function period_and_apsides( tc )
      A = tc.A;  S = tc.S;
      tc.verifyEqual( A.period(), 2*pi*sqrt( S.a^3/tc.mu ), 'RelTol', 1e-13 );
      tc.verifyEqual( A.apoapsis(), S.a*(1 + S.e), 'RelTol', 1e-14 );
      tc.verifyEqual( A.periapsis(), S.a*(1 - S.e), 'RelTol', 1e-14 );
      % the position at the periapsis time has the periapsis distance
      tp = S.t0 - S.M0/sqrt( tc.mu/S.a^3 );
      tc.verifyEqual( A.radius( tp ), A.periapsis(), 'RelTol', 1e-12 );
      tc.verifyEqual( A.radius( tp + A.period()/2 ), A.apoapsis(), 'RelTol', 1e-12 );
      tc.verifyEqual( A.position( tp + A.period() ), A.position( tp ), 'AbsTol', 1e-11 );
      % longitude of periapsis / apoapsis
      tc.verifyEqual( A.latitude_of_periapsis(), mod( S.omega + S.Omega, 2*pi ), 'AbsTol', 1e-14 );
      tc.verifyEqual( A.latitude_of_apoapsis(), mod( S.omega + S.Omega + pi, 2*pi ), 'AbsTol', 1e-14 );
    end

    function anomalies_and_longitude( tc )
      A = tc.A;  S = tc.S;  tt = tc.t;
      n = sqrt( tc.mu/S.a^3 );
      M = A.mean_anomaly( tt );
      tc.verifyEqual( M, S.M0 + n*(tt - S.t0), 'RelTol', 1e-14, 'AbsTol', 1e-14 );
      E = AstroTestHelpers.kepler_E( M, S.e );
      th = 2*atan2( sqrt( 1 + S.e )*sin( E/2 ), sqrt( 1 - S.e )*cos( E/2 ) );
      tc.verifyEqual( cos( A.true_anomaly( tt ) ), cos( th ), 'AbsTol', 1e-12 );
      tc.verifyEqual( sin( A.true_anomaly( tt ) ), sin( th ), 'AbsTol', 1e-12 );
      L = A.L_orbital( tt );
      tc.verifyEqual( cos( L ), cos( th + S.omega + S.Omega ), 'AbsTol', 1e-12 );
      tc.verifyEqual( sin( L ), sin( th + S.omega + S.Omega ), 'AbsTol', 1e-12 );
      tc.verifyEqual( A.L0_orbital(), A.L_orbital( S.t0 ), 'AbsTol', 1e-13 );
      tc.verifyEqual( cos( A.theta0_orbital() ), cos( A.true_anomaly( S.t0 ) ), 'AbsTol', 1e-13 );
      tc.verifyEqual( A.theta0(), A.theta0_orbital() );
      % number of revolutions
      tc.verifyEqual( A.number_of_revolution( tt ), floor( M/(2*pi) ) );
      % E_angle
      tc.verifyEqual( A.E_angle( tt ), mod( E, 2*pi ), 'AbsTol', 1e-12 );
      tc.verifyEqual( A.E0_angle(), AstroTestHelpers.kepler_E( S.M0, S.e ), 'AbsTol', 1e-13 );
      % L_orbital derivatives
      h = 1e-3;
      tc.verifyEqual( A.L_orbital_D( tt ), (A.L_orbital( tt + h ) - A.L_orbital( tt - h ))/(2*h), 'RelTol', 1e-6 );
      tc.verifyEqual( A.L_orbital_DD( tt ), (A.L_orbital_D( tt + h ) - A.L_orbital_D( tt - h ))/(2*h), 'RelTol', 1e-6, 'AbsTol', 1e-10 );
    end

    function L_orbital_counts_revolutions( tc )
      A = tc.A;  T = A.period();
      dt = linspace( 0, 3*T, 61 );
      L = A.L_orbital( 54000, dt );
      tc.verifySize( L, size( dt ) );
      tc.verifyGreaterThan( diff( L ), 0 );                         % continuous and increasing
      tc.verifyEqual( L(end) - L(1), 6*pi, 'AbsTol', 1e-10 );       % three revolutions
      tc.verifyEqual( L(1), A.L_orbital( 54000 ), 'AbsTol', 1e-14 );
      tc.verifyError( @() A.L_orbital(), 'Astro:L_orbital' );
    end

    function time_from_L_angle( tc )
      A = tc.A;  T = A.period();
      L = [0.1 1 2 4 6];  t0 = 54321;
      tm = A.time_from_L_angle( t0, L );
      tc.verifyGreaterThanOrEqual( tm, t0 - 1e-9 );
      tc.verifyLessThanOrEqual( tm, t0 + T + 1e-9 );
      tc.verifyEqual( cos( A.L_orbital( tm ) ), cos( L ), 'AbsTol', 1e-10 );
      tc.verifyEqual( sin( A.L_orbital( tm ) ), sin( L ), 'AbsTol', 1e-10 );
      % any multiple of 2 pi is accepted
      tc.verifyEqual( A.time_from_L_angle( t0, L + 4*pi ), tm, 'AbsTol', 1e-8 );
    end

    function L_from_true_anomaly( tc )
      A = tc.A;
      nu = [0 1 2 3];
      tc.verifyEqual( A.L_from_true_anomaly( nu ), nu + tc.S.Omega + tc.S.omega, 'AbsTol', 1e-14 );
    end

    function anomaly_solvers( tc )
      A = tc.A;  e = tc.S.e;  n = sqrt( tc.mu/tc.S.a^3 );
      M = [0.2 1 2.5 4 6];
      R = A.mean_anomaly_to_E( M, 3 );
      tc.verifySize( R, [4 numel( M )] );
      E = AstroTestHelpers.kepler_E( mod( M, 2*pi ), e );
      tc.verifyEqual( R(1,:), E, 'AbsTol', 1e-12 );
      % derivatives with respect to time: E' = n/(1-e cos E), ...
      Ed = n./(1 - e*cos( E ));
      tc.verifyEqual( R(2,:), Ed, 'RelTol', 1e-11 );
      Edd = -n^2*e*sin( E )./(1 - e*cos( E )).^3;
      tc.verifyEqual( R(3,:), Edd, 'RelTol', 1e-10, 'AbsTol', 1e-14 );
      R0 = A.mean_anomaly_to_E( M, 0 );
      tc.verifySize( R0, [1 numel( M )] );
      % eval_E: same on the time scale of the orbit
      tt = tc.t;
      Re = A.eval_E( tt, 2 );
      tc.verifyEqual( Re(1,:), A.E_angle( tt ), 'AbsTol', 1e-12 );
      h = 1e-4;
      tc.verifyEqual( Re(2,:), (A.E_angle( tt + h ) - A.E_angle( tt - h ))/(2*h), 'RelTol', 1e-6, 'AbsTol', 1e-9 );
      % eval_L
      Rl = A.eval_L( tt, 2 );
      tc.verifyEqual( cos( Rl(1,:) ), cos( A.L_orbital( tt ) ), 'AbsTol', 1e-12 );
      tc.verifyEqual( Rl(2,:), A.L_orbital_D( tt ), 'RelTol', 1e-10 );
      tc.verifyEqual( Rl(3,:), A.L_orbital_DD( tt ), 'RelTol', 1e-9, 'AbsTol', 1e-14 );
    end

    function hyperbolic_orbit( tc )
      A = tc.AH;  D = tc.H;
      tc.verifyGreaterThan( A.orbit_energy(), 0 );
      tc.verifyLessThan( A.a_orbital(), 0 );
      tt = D.t0 + [ -30 0 17 100 300 ];
      P = A.position( tt );
      % conic equation r = p/(1 + e cos(theta))
      th = A.true_anomaly( tt );
      p = D.a*(1 - D.e^2);
      tc.verifyEqual( sqrt( sum( P.^2 ) ), p./(1 + D.e*cos( th )), 'RelTol', 1e-11 );
      % hyperbolic anomaly and the mean anomaly: e sinh H - H = M
      Hh = A.H_angle( tt );
      tc.verifyEqual( D.e*sinh( Hh ) - Hh, A.mean_anomaly( tt ), 'AbsTol', 1e-10 );
      tc.verifyEqual( A.H0_angle(), AstroTestHelpers.kepler_H( D.M0, D.e ), 'AbsTol', 1e-12 );
      n = sqrt( D.muS/(-D.a)^3 );
      R = A.mean_anomaly_to_H( D.M0 + n*(tt - D.t0), 1 );
      tc.verifyEqual( R(1,:), Hh, 'AbsTol', 1e-11 );
      tc.verifyEqual( R(2,:), n./(D.e*cosh( Hh ) - 1), 'RelTol', 1e-10 );
      % no period: time_from_L_angle is an error for hyperbolic orbits
      tc.verifyError( @() A.time_from_L_angle( 54000, 1 ), 'Astro:error' );
      tc.verifyTrue( A.check_for_consistency() );
    end

    % ---------------------------------------------------------------- frames
    function frames( tc )
      A = tc.A;  tt = tc.t;
      N = A.normal();
      P = A.position( tt );  V = A.velocity( tt );
      Hv = cross( P, V );
      tc.verifyEqual( N, Hv(:,1)/norm( Hv(:,1) ), 'AbsTol', 1e-13 );
      tc.verifyEqual( N, [sin( tc.S.Omega )*sin( tc.S.i ); -cos( tc.S.Omega )*sin( tc.S.i ); cos( tc.S.i )], 'AbsTol', 1e-14 );
      E = A.ellipse_frame();
      tc.verifyEqual( E*E', eye( 3 ), 'AbsTol', 1e-14 );
      tc.verifyEqual( E(3,:)', N, 'AbsTol', 1e-14 );
      % equinoctial frame: P = r (cos(L) fhat + sin(L) ghat)
      LL = A.L_orbital( tt );
      Pf = (E(1,:)'*cos( LL ) + E(2,:)'*sin( LL )) .* A.radius( tt );
      tc.verifyEqual( Pf, P, 'AbsTol', 1e-12 );
      % local frames: rows (radial, transversal, normal)
      L = A.L_orbital( tt );
      M3 = A.local_frame_by_L( L );
      tc.verifySize( M3, [3 3 numel( tt )] );
      Mt = A.local_frame( tt );
      tc.verifyEqual( M3, Mt, 'AbsTol', 1e-13 );
      for k = 1:numel( tt )
        Mk = M3(:,:,k);
        tc.verifyEqual( Mk*Mk', eye( 3 ), 'AbsTol', 1e-13 );
        tc.verifyEqual( det( Mk ), 1, 'AbsTol', 1e-13 );
        tc.verifyEqual( Mk(1,:)', P(:,k)/norm( P(:,k) ), 'AbsTol', 1e-12 );
        tc.verifyEqual( Mk(3,:)', N, 'AbsTol', 1e-13 );
      end
      tc.verifySize( A.local_frame( 54000 ), [3 3] );
    end

    % ------------------------------------------------- gradients/Jacobians
    function gradients_at_epoch( tc )
      for X = {tc.A, tc.AH}
        A = X{1};  D = AstroTestHelpers.eq_data( A );
        pairs = { @(B) B.theta0_orbital(), @(B) B.theta0_EQ_gradient(); @(B) B.M0_orbital(), @(B) B.M0_EQ_gradient() };
        if A.e_orbital() < 1
          pairs(end+1,:) = { @(B) B.E0_angle(), @(B) B.E0_EQ_gradient() }; %#ok<AGROW>
        else
          pairs(end+1,:) = { @(B) B.H0_angle(), @(B) B.H0_EQ_gradient() }; %#ok<AGROW>
        end
        for r = 1:size( pairs, 1 )
          G  = pairs{r,2}( A );
          Gfd = AstroTestHelpers.fd_jacobian( D, pairs{r,1} );
          tc.verifySize( G, [6 1] );
          tc.verifyEqual( G, Gfd', 'RelTol', 1e-6, 'AbsTol', 1e-7, sprintf( 'e=%g row %d', A.e_orbital(), r ) );
        end
      end
    end

    function gradients_in_time( tc )
      for X = {tc.A, tc.AH}
        A = X{1};  D = AstroTestHelpers.eq_data( A );
        tt = D.t0 + 50;
        if A.e_orbital() < 1, ang = @(B) B.E_angle( tt ); gang = @(B) B.E_EQ_gradient( tt );
        else,                 ang = @(B) B.H_angle( tt ); gang = @(B) B.H_EQ_gradient( tt ); end
        tests = { ang, gang; @(B) B.L_orbital( tt ), @(B) B.L_orbital_EQ_gradient( tt ) };
        for r = 1:2
          [v,G] = tests{r,2}( A );
          tc.verifyEqual( v, tests{r,1}( A ), 'AbsTol', 1e-13 );
          tc.verifyEqual( G, AstroTestHelpers.fd_jacobian( D, tests{r,1} )', 'RelTol', 1e-6, 'AbsTol', 1e-7 );
        end
        tc.verifyEqual( A.radius_EQ_gradient( tt ), AstroTestHelpers.fd_jacobian( D, @(B) B.radius( tt ) )', 'RelTol', 1e-6, 'AbsTol', 1e-7 );
        tc.verifyEqual( A.absolute_velocity_EQ_gradient( tt ), AstroTestHelpers.fd_jacobian( D, @(B) B.absolute_velocity( tt ) )', 'RelTol', 1e-6, 'AbsTol', 1e-8 );
      end
      % several times at once
      A = tc.A;  tt = tc.t;
      [v,G] = A.E_EQ_gradient( tt );
      tc.verifySize( v, size( tt ) );
      tc.verifySize( G, [6 numel( tt )] );
      tc.verifySize( A.radius_EQ_gradient( tt ), [6 numel( tt )] );
    end

    function jacobians( tc )
      for X = {tc.A, tc.AH}
        A = X{1};  D = AstroTestHelpers.eq_data( A );
        tt = D.t0 + 40;  L0 = D.L + 0.3;
        % Jacobians of the state at time t with respect to (p,f,g,h,k,L0)
        Jp = A.position_EQ_jacobian( tt );
        Jv = A.velocity_EQ_jacobian( tt );
        tc.verifySize( Jp, [3 6] );
        tc.verifyEqual( Jp, AstroTestHelpers.fd_jacobian( D, @(B) B.position( tt ) ), 'RelTol', 1e-6, 'AbsTol', 1e-8 );
        tc.verifyEqual( Jv, AstroTestHelpers.fd_jacobian( D, @(B) B.velocity( tt ) ), 'RelTol', 1e-6, 'AbsTol', 1e-9 );
        tc.verifyEqual( A.position_EQ_jacobian_FD( tt ), Jp, 'RelTol', 1e-5, 'AbsTol', 1e-7 );
        tc.verifyEqual( A.velocity_EQ_jacobian_FD( tt ), Jv, 'RelTol', 1e-5, 'AbsTol', 1e-8 );
        % Jacobians at a given true longitude L0 (the longitude is not a variable)
        names = {'p','f','g','h','k'};
        B = Astro();  J0 = A.position0_EQ_jacobian( L0 );  V0 = A.velocity0_EQ_jacobian( L0 );
        for c = 1:5
          h = 1e-6;
          Dp = D;  Dp.(names{c}) = D.(names{c}) + h;  B.setup_Equinoctial( Dp );  Pp = B.position_by_L( L0 );  Vp = B.velocity_by_L( L0 );
          Dm = D;  Dm.(names{c}) = D.(names{c}) - h;  B.setup_Equinoctial( Dm );  Pm = B.position_by_L( L0 );  Vm = B.velocity_by_L( L0 );
          tc.verifyEqual( J0(:,c), (Pp - Pm)/(2*h), 'RelTol', 1e-6, 'AbsTol', 1e-8 );
          tc.verifyEqual( V0(:,c), (Vp - Vm)/(2*h), 'RelTol', 1e-6, 'AbsTol', 1e-9 );
        end
      end
    end

    function wrappers_reject_bad_input( tc )
      tc.verifyError( @() tc.A.position_EQ_jacobian( [1 2] ), 'Astro:error' );
      tc.verifyError( @() tc.A.local_frame_by_L( [] ), 'Astro:error' );
    end

  end

end

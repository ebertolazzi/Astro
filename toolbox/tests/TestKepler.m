classdef TestKepler < matlab.unittest.TestCase
  % TESTKEPLER  Tests of the static functions of AstroKepler: anomalies,
  % element conversions, invariants, frames, Gauss equations, sanity checks.
  % Reference values come from closed formulas coded in MATLAB.

  properties
    mu
    K        % elliptic Keplerian elements
    KH       % hyperbolic Keplerian elements
  end

  methods (TestMethodSetup)
    function build( tc )
      tc.mu = AstroTestHelpers.mu();
      tc.K  = AstroKepler.make_keplerian( 1.5, 0.3, 0.5, 0.4, 0.7 );
      tc.KH = AstroKepler.make_keplerian( -2.0, 1.5, 0.5, 0.4, 0.7 );
    end
  end

  methods (Test)

    % ----------------------------------------------------------- builders
    function builders( tc )
      EQ = AstroKepler.make_equinoctial( 1, 2, 3, 4, 5 );
      tc.verifyEqual( EQ, struct( 'p', 1, 'f', 2, 'g', 3, 'h', 4, 'k', 5, 'retrograde', false ) );
      EQ = AstroKepler.make_equinoctial( 1, 2, 3, 4, 5, true );
      tc.verifyTrue( EQ.retrograde );
      K = AstroKepler.make_keplerian( 1, 0.1, 0.2, 0.3, 0.4 );
      tc.verifyEqual( fieldnames( K )', {'a','e','i','Omega','omega'} );
      tc.verifyEqual( [K.a K.e K.i K.Omega K.omega], [1 0.1 0.2 0.3 0.4] );
    end

    % ---------------------------------------------------------- anomalies
    function elliptic_anomalies( tc )
      e = [0 0.1 0.5 0.9 0.99];  M = [0.3 1.2 2.9 4.4 6.0];
      E = AstroKepler.mean_anomaly_to_E( M, e );
      tc.verifyEqual( E, AstroTestHelpers.kepler_E( M, e ), 'AbsTol', 1e-12 );
      th = AstroKepler.eccentric_anomaly_to_true_anomaly( E, e );
      tc.verifyEqual( th, AstroKepler.E_to_true_anomaly( E, e ) );
      ref = 2*atan2( sqrt( 1 + e).*sin( E/2 ), sqrt( 1 - e ).*cos( E/2 ) );
      tc.verifyEqual( cos( th ), cos( ref ), 'AbsTol', 1e-13 );
      tc.verifyEqual( sin( th ), sin( ref ), 'AbsTol', 1e-13 );
      % round trips
      tc.verifyEqual( cos( AstroKepler.true_anomaly_to_eccentric_anomaly( th, e ) ), cos( E ), 'AbsTol', 1e-12 );
      tc.verifyEqual( sin( AstroKepler.true_anomaly_to_eccentric_anomaly( th, e ) ), sin( E ), 'AbsTol', 1e-12 );
      tc.verifyEqual( cos( AstroKepler.eccentric_anomaly_to_mean_anomaly( E, e ) ), cos( M ), 'AbsTol', 1e-12 );
      tc.verifyEqual( sin( AstroKepler.eccentric_anomaly_to_mean_anomaly( E, e ) ), sin( M ), 'AbsTol', 1e-12 );
      Mt = AstroKepler.true_anomaly_to_mean_anomaly( th, e );
      tc.verifyEqual( cos( Mt ), cos( M ), 'AbsTol', 1e-12 );
      tc.verifyEqual( sin( Mt ), sin( M ), 'AbsTol', 1e-12 );
      tht = AstroKepler.mean_anomaly_to_true_anomaly( M, e );
      tc.verifyEqual( cos( tht ), cos( th ), 'AbsTol', 1e-12 );
      tc.verifyEqual( sin( tht ), sin( th ), 'AbsTol', 1e-12 );
      % scalar broadcast and shape
      tc.verifySize( AstroKepler.mean_anomaly_to_E( M, 0.2 ), size( M ) );
      tc.verifySize( AstroKepler.mean_anomaly_to_E( 1.0, e ), size( e ) );
      tc.verifyEqual( AstroKepler.mean_anomaly_to_E( [M; M], 0.2 ), [1;1]*AstroKepler.mean_anomaly_to_E( M, 0.2 ) );
    end

    function hyperbolic_anomalies( tc )
      e = [1.1 1.5 3 10];  M = [-2 -0.4 0.7 5];
      H = AstroKepler.mean_anomaly_to_H( M, e );
      tc.verifyEqual( H, AstroTestHelpers.kepler_H( M, e ), 'AbsTol', 1e-11 );
      tc.verifyEqual( e.*sinh( H ) - H, M, 'AbsTol', 1e-11 );
      th = AstroKepler.H_to_true_anomaly( H, e );
      ref = 2*atan( sqrt( (e + 1)./(e - 1) ).*tanh( H/2 ) );
      tc.verifyEqual( th, ref, 'AbsTol', 1e-12 );
      tc.verifyEqual( AstroKepler.true_anomaly_to_H( th, e ), H, 'AbsTol', 1e-11 );
      tc.verifyEqual( AstroKepler.H_to_mean_anomaly( H, e ), M, 'AbsTol', 1e-11 );
    end

    % -------------------------------------------------- element conversions
    function keplerian_equinoctial_conversion( tc )
      for K = { tc.K, tc.KH, AstroKepler.make_keplerian( 2, 0.05, 2.6, 5.1, 4.0 ) }
        K = K{1};
        theta = 0.9;
        [EQ,L] = AstroKepler.from_Keplerian_to_Equinoctial( K, theta );
        ret = K.i > pi/2;
        tc.verifyEqual( EQ.retrograde, ret );
        I = 1 - 2*ret;
        tc.verifyEqual( EQ.p, K.a*(1 - K.e^2), 'RelTol', 1e-13 );
        tc.verifyEqual( EQ.f, K.e*cos( K.omega + I*K.Omega ), 'AbsTol', 1e-13 );
        tc.verifyEqual( EQ.g, K.e*sin( K.omega + I*K.Omega ), 'AbsTol', 1e-13 );
        tc.verifyEqual( EQ.h, tan( K.i/2 )^I*cos( K.Omega ), 'RelTol', 1e-12 );
        tc.verifyEqual( EQ.k, tan( K.i/2 )^I*sin( K.Omega ), 'RelTol', 1e-12 );
        tc.verifyEqual( cos( L ), cos( theta + K.omega + I*K.Omega ), 'AbsTol', 1e-13 );
        tc.verifyEqual( sin( L ), sin( theta + K.omega + I*K.Omega ), 'AbsTol', 1e-13 );
        EQ1 = AstroKepler.from_Keplerian_to_Equinoctial( K );
        tc.verifyEqual( EQ1, EQ );
        % back
        [K2,th2] = AstroKepler.from_equinoctial_to_Keplerian( EQ, L );
        tc.verifyEqual( [K2.a K2.e K2.i], [K.a K.e K.i], 'RelTol', 1e-12 );
        tc.verifyEqual( cos( [K2.Omega K2.omega th2] ), cos( [K.Omega K.omega theta] ), 'AbsTol', 1e-11 );
        tc.verifyEqual( sin( [K2.Omega K2.omega th2] ), sin( [K.Omega K.omega theta] ), 'AbsTol', 1e-11 );
        K3 = AstroKepler.from_equinoctial_to_Keplerian( EQ );
        tc.verifyEqual( K3.a, K.a, 'RelTol', 1e-12 );
      end
    end

    function conversions_are_vectorised( tc )
      N = 5;
      K = AstroKepler.make_keplerian( linspace( 1, 3, N ), linspace( 0.1, 0.6, N ), linspace( 0.2, 1.4, N ), linspace( 0, 5, N ), linspace( 1, 4, N ) );
      th = linspace( 0.1, 5, N );
      [EQ,L] = AstroKepler.from_Keplerian_to_Equinoctial( K, th );
      tc.verifySize( EQ.p, [1 N] );
      tc.verifySize( L, [1 N] );
      [P,V] = AstroKepler.Keplerian_to_point_and_velocity( K, th, tc.mu );
      tc.verifySize( P, [3 N] );
      for n = 1:N
        Kn = structfun( @(x) x(n), K, 'UniformOutput', false );
        [Pn,Vn] = AstroKepler.Keplerian_to_point_and_velocity( Kn, th(n), tc.mu );
        tc.verifyEqual( P(:,n), Pn );
        tc.verifyEqual( V(:,n), Vn );
      end
      % broadcast of a scalar field
      K1 = K;  K1.e = 0.2;
      [P1,~] = AstroKepler.Keplerian_to_point_and_velocity( K1, th, tc.mu );
      tc.verifySize( P1, [3 N] );
      tc.verifyError( @() AstroKepler.Keplerian_to_point_and_velocity( K, [1 2 3], tc.mu ), 'Astro:error' );
    end

    function keplerian_state_reference( tc )
      for X = { tc.K, tc.KH }
        K = X{1};  mu = tc.mu;
        for theta = [0.2 1 2.5]
          [P,V] = AstroKepler.Keplerian_to_point_and_velocity( K, theta, mu );
          p = K.a*(1 - K.e^2);  r = p/(1 + K.e*cos( theta ));
          R = AstroTestHelpers.rot313( K.Omega, K.i, K.omega );
          Pref = R*[r*cos( theta ); r*sin( theta ); 0];
          Vref = R*sqrt( mu/p )*[-sin( theta ); K.e + cos( theta ); 0];
          tc.verifyEqual( P, Pref, 'AbsTol', 1e-13 );
          tc.verifyEqual( V, Vref, 'AbsTol', 1e-15 );
        end
      end
    end

    function state_to_elements_round_trip( tc )
      mu = tc.mu;
      states = { tc.K, tc.KH, AstroKepler.make_keplerian( 2, 0.05, 2.6, 5.1, 4.0 ), AstroKepler.make_keplerian( 1, 0.4, 0, 0, 1.0 ) };
      for X = states
        K = X{1};  theta = 1.3;
        [P,V] = AstroKepler.Keplerian_to_point_and_velocity( K, theta, mu );
        [EQ,L,K2,th2,M0] = AstroKepler.point_and_velocity_to_Equinoctial_and_Keplerian( P, V, mu );
        tc.verifyEqual( [K2.a K2.e K2.i], [K.a K.e K.i], 'RelTol', 1e-11, 'AbsTol', 1e-13 );
        tc.verifyEqual( cos( th2 ), cos( theta ), 'AbsTol', 1e-10 );
        if K.e < 1
          tc.verifyEqual( cos( M0 ), cos( AstroKepler.true_anomaly_to_mean_anomaly( theta, K.e ) ), 'AbsTol', 1e-10 );
        end
        [P2,V2] = AstroKepler.equinoctial_to_point_and_velocity( EQ, L, mu );
        tc.verifyEqual( P2, P, 'AbsTol', 1e-12 );
        tc.verifyEqual( V2, V, 'AbsTol', 1e-14 );
        [P3,V3] = AstroKepler.Keplerian_to_point_and_velocity( K2, th2, mu );
        tc.verifyEqual( P3, P, 'AbsTol', 1e-11 );
        tc.verifyEqual( V3, V, 'AbsTol', 1e-13 );
      end
    end

    function equinoctial_pointwise_functions( tc )
      EQ = AstroKepler.from_Keplerian_to_Equinoctial( tc.K );  mu = tc.mu;
      L = [0.2 1 2.5 4 6];
      P = AstroKepler.equinoctial_to_point( EQ, L );
      V = AstroKepler.equinoctial_to_velocity( EQ, L, mu );
      [P2,V2] = AstroKepler.equinoctial_to_point_and_velocity( EQ, L, mu );
      tc.verifyEqual( P2, P );  tc.verifyEqual( V2, V );
      tc.verifyEqual( AstroKepler.equinoctial_to_x( EQ, L ), P(1,:) );
      tc.verifyEqual( AstroKepler.equinoctial_to_y( EQ, L ), P(2,:) );
      tc.verifyEqual( AstroKepler.equinoctial_to_z( EQ, L ), P(3,:) );
      tc.verifyEqual( AstroKepler.equinoctial_to_vx( EQ, L, mu ), V(1,:) );
      tc.verifyEqual( AstroKepler.equinoctial_to_vy( EQ, L, mu ), V(2,:) );
      tc.verifyEqual( AstroKepler.equinoctial_to_vz( EQ, L, mu ), V(3,:) );
      tc.verifyEqual( AstroKepler.equinoctial_to_radius( EQ, L ), sqrt( sum( P.^2 ) ), 'RelTol', 1e-14 );
      tc.verifyEqual( AstroKepler.equinoctial_to_speed( EQ, L, mu ), sqrt( sum( V.^2 ) ), 'RelTol', 1e-14 );
      % radius formula r = p/(1 + f cos L + g sin L)
      tc.verifyEqual( AstroKepler.equinoctial_to_radius( EQ, L ), EQ.p./(1 + EQ.f*cos( L ) + EQ.g*sin( L )), 'RelTol', 1e-14 );
      % apsides, energy
      tc.verifyEqual( AstroKepler.equinoctial_to_apoapsis( EQ ), tc.K.a*(1 + tc.K.e), 'RelTol', 1e-13 );
      tc.verifyEqual( AstroKepler.equinoctial_to_periapsis( EQ ), tc.K.a*(1 - tc.K.e), 'RelTol', 1e-13 );
      tc.verifyEqual( AstroKepler.equinoctial_to_orbit_energy( EQ, mu ), -mu/(2*tc.K.a), 'RelTol', 1e-13 );
    end

    function mean_longitude_conversions( tc )
      EQ = AstroKepler.from_Keplerian_to_Equinoctial( tc.K );
      L = [0.2 1 2.5 4 5.5];
      lam = AstroKepler.true_longitude_to_mean_longitude( EQ, L );
      % lambda = omega_bar + M with omega_bar = atan2(g,f)
      wb = atan2( EQ.g, EQ.f );
      th = L - wb;
      M = AstroKepler.true_anomaly_to_mean_anomaly( mod( th, 2*pi ), tc.K.e );
      tc.verifyEqual( cos( lam ), cos( wb + M ), 'AbsTol', 1e-12 );
      tc.verifyEqual( sin( lam ), sin( wb + M ), 'AbsTol', 1e-12 );
      L2 = AstroKepler.mean_longitude_to_true_longitude( EQ, lam );
      tc.verifyEqual( cos( L2 ), cos( L ), 'AbsTol', 1e-12 );
      tc.verifyEqual( sin( L2 ), sin( L ), 'AbsTol', 1e-12 );
    end

    % ------------------------------------------------------------ invariants
    function invariants( tc )
      mu = tc.mu;  K = tc.K;
      [P,V] = AstroKepler.Keplerian_to_point_and_velocity( K, 1.1, mu );
      EQ = AstroKepler.point_and_velocity_to_Equinoctial_and_Keplerian( P, V, mu );
      tc.verifyEqual( AstroKepler.equinoctial_to_invariant_A( EQ ), K.a, 'RelTol', 1e-12 );
      tc.verifyEqual( AstroKepler.equinoctial_to_invariant_E( EQ ), K.e, 'RelTol', 1e-12 );
      tc.verifyEqual( AstroKepler.equinoctial_to_invariant_I( EQ ), K.i, 'RelTol', 1e-12 );
      tc.verifyEqual( AstroKepler.equinoctial_to_invariant_lowercase_omega( EQ ), K.omega, 'RelTol', 1e-11 );
      tc.verifyEqual( AstroKepler.equinoctial_to_invariant_uppercase_Omega( EQ ), K.Omega, 'RelTol', 1e-11 );
      Lv = AstroKepler.equinoctial_to_invariant_Lvec( EQ, mu );
      Av = AstroKepler.equinoctial_to_invariant_Avec( EQ, mu );
      tc.verifyEqual( Lv, cross( P, V ), 'AbsTol', 1e-15, 'angular momentum' );
      ev = cross( V, cross( P, V ) )/mu - P/norm( P );
      tc.verifyEqual( AstroKepler.eccentricity_vector( P, V, mu ), ev, 'AbsTol', 1e-13 );
      tc.verifyEqual( Av, mu*ev, 'AbsTol', 1e-15, 'Laplace-Runge-Lenz vector' );
      tc.verifyEqual( norm( ev ), K.e, 'RelTol', 1e-12 );
      tc.verifyEqual( dot( Lv, Av ), 0, 'AbsTol', 1e-16 );
      EQ2 = AstroKepler.invariant_to_equinoctial( Lv, Av, mu, false );
      tc.verifyEqual( [EQ2.p EQ2.f EQ2.g EQ2.h EQ2.k], [EQ.p EQ.f EQ.g EQ.h EQ.k], 'AbsTol', 1e-12 );
      % hyperbolic orbit: e > 1
      [P,V] = AstroKepler.Keplerian_to_point_and_velocity( tc.KH, 0.8, mu );
      tc.verifyEqual( norm( AstroKepler.eccentricity_vector( P, V, mu ) ), tc.KH.e, 'RelTol', 1e-12 );
    end

    % ---------------------------------------------------------------- frames
    function reference_frames( tc )
      EQ = AstroKepler.from_Keplerian_to_Equinoctial( tc.K );
      [f,g,w] = AstroKepler.equinoctial_to_reference( EQ );
      tc.verifyEqual( [f g w]'*[f g w], eye( 3 ), 'AbsTol', 1e-14 );
      tc.verifyEqual( cross( f, g ), w, 'AbsTol', 1e-14 );
      tc.verifyEqual( w, [sin( tc.K.Omega )*sin( tc.K.i ); -cos( tc.K.Omega )*sin( tc.K.i ); cos( tc.K.i )], 'AbsTol', 1e-14 );
      [X,Y,Z] = AstroKepler.Keplerian_to_reference( tc.K );
      R = AstroTestHelpers.rot313( tc.K.Omega, tc.K.i, tc.K.omega );
      tc.verifyEqual( [X Y Z], R, 'AbsTol', 1e-14 );
    end

    function RTN_frames( tc )
      mu = tc.mu;
      for X = { tc.K, tc.KH }
        K = X{1};
        [P,V] = AstroKepler.Keplerian_to_point_and_velocity( K, 0.7, mu );
        [Dr,Dt,Dn] = AstroKepler.point_and_velocity_to_Frenet_RTN( P, V );
        tc.verifyEqual( Dr, P/norm( P ), 'AbsTol', 1e-14 );
        Hv = cross( P, V );
        tc.verifyEqual( Dn, Hv/norm( Hv ), 'AbsTol', 1e-14 );
        tc.verifyEqual( Dt, cross( Dn, Dr ), 'AbsTol', 1e-14 );
        [EQ,L] = AstroKepler.from_Keplerian_to_Equinoctial( K, 0.7 );
        [Er,Et,En] = AstroKepler.equinoctial_to_Frenet_RTN( EQ, L );
        tc.verifyEqual( [Er Et En], [Dr Dt Dn], 'AbsTol', 1e-12 );
        R = AstroKepler.equinoctial_to_RTN_matrix( EQ, L );
        tc.verifyEqual( R, [Dr Dt Dn]', 'AbsTol', 1e-12 );   % rows: Trtn = R*Txyz
        T = [0.3; -0.2; 0.5];
        Txyz = AstroKepler.equinoctial_Trtn_to_Txyz( EQ, L, T );
        tc.verifyEqual( Txyz, R'*T, 'AbsTol', 1e-14 );
        tc.verifyEqual( AstroKepler.equinoctial_Txyz_to_Trtn( EQ, L, Txyz ), T, 'AbsTol', 1e-13 );
        Txyz = AstroKepler.point_and_velocity_Trtn_to_Txyz( P, V, T );
        tc.verifyEqual( Txyz, [Dr Dt Dn]*T, 'AbsTol', 1e-14 );
        tc.verifyEqual( AstroKepler.point_and_velocity_Txyz_to_Trtn( P, V, Txyz ), T, 'AbsTol', 1e-13 );
      end
      % vectorised: 3 x 3 x N
      EQ = AstroKepler.from_Keplerian_to_Equinoctial( tc.K );
      R = AstroKepler.equinoctial_to_RTN_matrix( EQ, [0.1 0.5 2] );
      tc.verifySize( R, [3 3 3] );
    end

    function gauss_equations( tc )
      % rate of the elements under a perturbing acceleration: compare the
      % Gauss matrix with the finite difference of the elements with respect to
      % an impulsive change of the velocity
      mu = tc.mu;
      for X = { tc.K, AstroKepler.make_keplerian( 2, 0.05, 2.6, 5.1, 4.0 ) }
        K = X{1};  th = 0.9;
        [P,V] = AstroKepler.Keplerian_to_point_and_velocity( K, th, mu );
        [EQ,L] = AstroKepler.from_Keplerian_to_Equinoctial( K, th );
        [A,b] = AstroKepler.equinoctial_matrix( EQ, L, mu );
        tc.verifySize( A, [6 3] );
        tc.verifySize( b, [1 1] );
        % unperturbed rate of L: sqrt(mu/p^3) (1 + f cos L + g sin L)^2
        tc.verifyEqual( b, sqrt( mu/EQ.p^3 )*(1 + EQ.f*cos( L ) + EQ.g*sin( L ))^2, 'RelTol', 1e-13 );
        Trtn = [0.4; -0.7; 0.9];
        Txyz = AstroKepler.equinoctial_Trtn_to_Txyz( EQ, L, Trtn );
        d = 1e-9;
        [EQp,Lp] = AstroKepler.point_and_velocity_to_Equinoctial_and_Keplerian( P, V + d*Txyz, mu );
        [EQm,Lm] = AstroKepler.point_and_velocity_to_Equinoctial_and_Keplerian( P, V - d*Txyz, mu );
        dEQ = [EQp.p-EQm.p; EQp.f-EQm.f; EQp.g-EQm.g; EQp.h-EQm.h; EQp.k-EQm.k; angle( exp( 1i*(Lp - Lm) ) )]/(2*d);
        tc.verifyEqual( A*Trtn, dEQ, 'RelTol', 1e-5, 'AbsTol', 1e-7 );
      end
    end

    % ---------------------------------------------------------- sanity checks
    function sanity_checks( tc )
      EQ = AstroKepler.from_Keplerian_to_Equinoctial( tc.K );
      tc.verifyTrue( AstroKepler.equinoctial_sanity_check( EQ ) );
      bad = EQ;  bad.p = -1;
      tc.verifyFalse( AstroKepler.equinoctial_sanity_check( bad ) );
      bad = EQ;  bad.f = 0.9;  bad.g = 0.9;
      tc.verifyFalse( AstroKepler.equinoctial_sanity_check( bad ) );
      bad = EQ;  bad.h = NaN;
      tc.verifyFalse( AstroKepler.equinoctial_sanity_check( bad ) );
      % vectorised
      V = AstroKepler.make_equinoctial( [1 -1], [0 0], [0 0], [0 0], [0 0] );
      tc.verifyEqual( logical( AstroKepler.equinoctial_sanity_check( V ) ), [true false] );
      tc.verifyTrue( AstroKepler.keplerian_sanity_check( tc.K ) );
      tc.verifyFalse( AstroKepler.keplerian_sanity_check( tc.KH ) );
      tc.verifyTrue( AstroKepler.keplerian_sanity_check( tc.KH, true ) );
      bad = tc.K;  bad.e = 2;
      tc.verifyFalse( AstroKepler.keplerian_sanity_check( bad ) );
      bad = tc.K;  bad.a = NaN;
      tc.verifyFalse( AstroKepler.keplerian_sanity_check( bad, true ) );
      % singularities
      tc.verifyFalse( AstroKepler.keplerian_is_singular( tc.K ) );
      Ks = tc.K;  Ks.e = 0;
      tc.verifyTrue( AstroKepler.keplerian_is_singular( Ks ) );
      Ks = tc.K;  Ks.i = 0;
      tc.verifyTrue( AstroKepler.keplerian_is_singular( Ks ) );
      Ks.i = 1e-10;
      tc.verifyTrue( AstroKepler.keplerian_is_singular( Ks ) );
      tc.verifyFalse( AstroKepler.keplerian_is_singular( Ks, 1e-12 ) );   % tolerance on sin(i)
      tc.verifyFalse( AstroKepler.equinoctial_is_singular( EQ ) );
      % prograde representation: singular for i = pi (h,k diverge); i = 0 (h=k=0) is regular
      tc.verifyFalse( AstroKepler.equinoctial_is_singular( AstroKepler.make_equinoctial( 1, 0, 0, 0, 0 ) ) );
      tc.verifyTrue( AstroKepler.equinoctial_is_singular( AstroKepler.make_equinoctial( 1, 0, 0, 1e12, 0 ), 1e-8 ) );
      % retrograde representation: singular for i = 0 (h,k diverge)
      tc.verifyTrue( AstroKepler.equinoctial_is_singular( AstroKepler.make_equinoctial( 1, 0, 0, 1e12, 0, true ) ) );
      tc.verifyFalse( AstroKepler.equinoctial_is_singular( AstroKepler.make_equinoctial( 1, 0, 0, 0, 0, true ) ) );
    end

    function info_text( tc )
      EQ = AstroKepler.from_Keplerian_to_Equinoctial( tc.K );
      txt = AstroKepler.equinoctial_info( EQ );
      tc.verifyTrue( ischar( txt ) && contains( txt, 'p' ) );
      txt = AstroKepler.keplerian_info( tc.K );
      tc.verifyTrue( contains( txt, '1.5' ) );
    end

    function errors( tc )
      tc.verifyError( @() AstroKeplerMexWrapper( 'no_such_function' ), 'Astro:error' );
      tc.verifyError( @() AstroKepler.mean_anomaly_to_E( [1 2 3], [0.1 0.2] ), 'Astro:error' );
      tc.verifyError( @() AstroKepler.equinoctial_to_point( struct( 'p', 1 ), 0 ), 'Astro:error' );
    end

  end

end

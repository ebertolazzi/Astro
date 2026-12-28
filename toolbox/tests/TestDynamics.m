classdef TestDynamics < matlab.unittest.TestCase
  % TESTDYNAMICS  Quaternions, quaternionic elements and equations of motion.

  properties
    mu
    K
  end

  methods (TestMethodSetup)
    function build( tc )
      tc.mu = AstroTestHelpers.mu();
      tc.K  = AstroKepler.make_keplerian( 1.5, 0.3, 0.5, 0.4, 0.7 );
    end
  end

  methods (Test)

    function quaternion_rotation( tc )
      % quaternion (cos(a/2), sin(a/2) n) is the rotation of the angle a about n
      n = [1;2;2]/3;  a = 0.8;
      q = [cos( a/2 ); sin( a/2 )*n];
      R = AstroDynamics.quaternion_to_rotation( q );
      K = [0 -n(3) n(2); n(3) 0 -n(1); -n(2) n(1) 0];
      Rref = eye( 3 ) + sin( a )*K + (1 - cos( a ))*K*K;
      tc.verifyEqual( R, Rref, 'AbsTol', 1e-14 );
      tc.verifyEqual( R'*R, eye( 3 ), 'AbsTol', 1e-14 );
      q2 = AstroDynamics.rotation_to_quaternion( R );
      tc.verifyEqual( q2*sign( q2(1) ), q, 'AbsTol', 1e-14 );
      % q and -q are the same rotation
      tc.verifyEqual( AstroDynamics.quaternion_to_rotation( -q ), R, 'AbsTol', 1e-15 );
      % identity
      tc.verifyEqual( AstroDynamics.quaternion_to_rotation( [1;0;0;0] ), eye( 3 ) );
      tc.verifyEqual( AstroDynamics.rotation_to_quaternion( eye( 3 ) ), [1;0;0;0] );
      % a rotation of pi
      Rpi = diag( [1 -1 -1] );
      qpi = AstroDynamics.rotation_to_quaternion( Rpi );
      tc.verifyEqual( abs( qpi ), [0;1;0;0], 'AbsTol', 1e-14 );
      % vectorised
      qq = [q, [1;0;0;0], q2];
      RR = AstroDynamics.quaternion_to_rotation( qq );
      tc.verifySize( RR, [3 3 3] );
      tc.verifyEqual( RR(:,:,1), R, 'AbsTol', 1e-15 );
      tc.verifyEqual( AstroDynamics.rotation_to_quaternion( RR ), [q2*sign( q2(1) ), [1;0;0;0], q2*sign( q2(1) )], 'AbsTol', 1e-14 );
    end

    function quaternionic_state_round_trip( tc )
      mu = tc.mu;
      for K = { tc.K, AstroKepler.make_keplerian( 2, 0.05, 2.6, 5.1, 4.0 ), AstroKepler.make_keplerian( 1, 0.4, 0, 0, 1.0 ) }
        K = K{1};
        [P,V] = AstroKepler.Keplerian_to_point_and_velocity( K, 0.9, mu );
        Q = AstroDynamics.point_and_velocity_to_quaternionic( P, V, mu );
        tc.verifyTrue( all( isfield( Q, {'p','f','g','q0','q1','q2','q3','theta'} ) ) );
        tc.verifyEqual( norm( [Q.q0 Q.q1 Q.q2 Q.q3] ), 1, 'AbsTol', 1e-14 );
        tc.verifyEqual( Q.p, K.a*(1 - K.e^2), 'RelTol', 1e-12 );
        tc.verifyEqual( hypot( Q.f, Q.g ), K.e, 'RelTol', 1e-12 );
        [P2,V2] = AstroDynamics.quaternionic_to_point_and_velocity( Q, mu );
        tc.verifyEqual( P2, P, 'AbsTol', 1e-13 );
        tc.verifyEqual( V2, V, 'AbsTol', 1e-15 );
        tc.verifyTrue( logical( AstroDynamics.quaternionic_sanity_check( Q ) ) );
      end
    end

    function quaternionic_hyperbolic_state( tc )
      mu = tc.mu;
      K = AstroKepler.make_keplerian( -2, 1.5, 0.5, 0.4, 0.7 );
      [P,V] = AstroKepler.Keplerian_to_point_and_velocity( K, 0.8, mu );
      Q = AstroDynamics.point_and_velocity_to_quaternionic( P, V, mu );
      [P2,V2] = AstroDynamics.quaternionic_to_point_and_velocity( Q, mu );
      tc.verifyEqual( P2, P, 'AbsTol', 1e-13 );
      tc.verifyEqual( V2, V, 'AbsTol', 1e-15 );
      tc.verifyFalse( logical( AstroDynamics.quaternionic_sanity_check( Q ) ) );   % f^2+g^2 > 1
    end

    function quaternionic_equinoctial( tc )
      mu = tc.mu;
      [EQ,L] = AstroKepler.from_Keplerian_to_Equinoctial( tc.K, 0.9 );
      Q = AstroDynamics.equinoctial_to_quaternionic( EQ, L );
      [P,V] = AstroKepler.equinoctial_to_point_and_velocity( EQ, L, mu );
      [P2,V2] = AstroDynamics.quaternionic_to_point_and_velocity( Q, mu );
      tc.verifyEqual( P2, P, 'AbsTol', 1e-13 );
      tc.verifyEqual( V2, V, 'AbsTol', 1e-15 );
      [EQ2,L2] = AstroDynamics.quaternionic_to_equinoctial( Q );
      tc.verifyEqual( [EQ2.p EQ2.f EQ2.g EQ2.h EQ2.k], [EQ.p EQ.f EQ.g EQ.h EQ.k], 'AbsTol', 1e-12 );
      tc.verifyEqual( cos( L2 ), cos( L ), 'AbsTol', 1e-12 );
      tc.verifyEqual( sin( L2 ), sin( L ), 'AbsTol', 1e-12 );
    end

    function make_and_sanity( tc )
      Q = AstroDynamics.make_quaternionic( 1, 0.1, 0.2, 1, 0, 0, 0, 0.5 );
      tc.verifyEqual( fieldnames( Q )', {'p','f','g','q0','q1','q2','q3','theta'} );
      tc.verifyTrue( logical( AstroDynamics.quaternionic_sanity_check( Q ) ) );
      bad = Q;  bad.q0 = 2;
      tc.verifyFalse( logical( AstroDynamics.quaternionic_sanity_check( bad ) ) );
      tc.verifyTrue( logical( AstroDynamics.quaternionic_sanity_check( bad, 10 ) ) );   % loose tolerance
      bad = Q;  bad.p = -1;
      tc.verifyFalse( logical( AstroDynamics.quaternionic_sanity_check( bad ) ) );
      bad = Q;  bad.f = 0.9;  bad.g = 0.9;
      tc.verifyFalse( logical( AstroDynamics.quaternionic_sanity_check( bad ) ) );
      bad = Q;  bad.theta = Inf;
      tc.verifyFalse( logical( AstroDynamics.quaternionic_sanity_check( bad ) ) );
      txt = AstroDynamics.quaternionic_info( Q );
      tc.verifyTrue( ischar( txt ) && ~isempty( txt ) );
    end

    function cartesian_eom( tc )
      mu = tc.mu;
      [P,V] = AstroKepler.Keplerian_to_point_and_velocity( tc.K, 0.9, mu );
      T = [1e-6; 2e-6; -3e-6];
      dX = AstroDynamics.cartesian_eom( P, V, T, mu );
      tc.verifySize( dX, [6 1] );
      Txyz = AstroKepler.point_and_velocity_Trtn_to_Txyz( P, V, T );
      tc.verifyEqual( dX, [V; -mu*P/norm( P )^3 + Txyz], 'RelTol', 1e-13, 'AbsTol', 1e-18 );
      tc.verifySize( AstroDynamics.cartesian_eom( [P P], [V V], [T T], mu ), [6 2] );
    end

    function equations_of_motion_consistency( tc )
      % one step of the Cartesian equations compared with the rates of each
      % set of elements (Keplerian, equinoctial, quaternionic)
      mu = tc.mu;  th = 0.9;
      T = [2e-6; -1e-6; 3e-6];
      [P,V] = AstroKepler.Keplerian_to_point_and_velocity( tc.K, th, mu );
      dX = AstroDynamics.cartesian_eom( P, V, T, mu );
      h = 1e-4;  % days
      P1 = P + h*dX(1:3);  V1 = V + h*dX(4:6);
      P0 = P - h*dX(1:3);  V0 = V - h*dX(4:6);

      % equinoctial
      [EQ,L] = AstroKepler.from_Keplerian_to_Equinoctial( tc.K, th );
      dE = AstroDynamics.equinoctial_eom( EQ, L, T, mu );
      tc.verifySize( dE, [6 1] );
      [EQ1,L1] = AstroKepler.point_and_velocity_to_Equinoctial_and_Keplerian( P1, V1, mu );
      [EQ0,L0] = AstroKepler.point_and_velocity_to_Equinoctial_and_Keplerian( P0, V0, mu );
      fd = [EQ1.p-EQ0.p; EQ1.f-EQ0.f; EQ1.g-EQ0.g; EQ1.h-EQ0.h; EQ1.k-EQ0.k; angle( exp( 1i*(L1-L0) ) )]/(2*h);
      tc.verifyEqual( dE, fd, 'RelTol', 1e-5, 'AbsTol', 1e-9 );
      % Gauss equations of AstroKepler
      [A,b] = AstroKepler.equinoctial_matrix( EQ, L, mu );
      tc.verifyEqual( dE, A*T + [0;0;0;0;0;b], 'RelTol', 1e-13, 'AbsTol', 1e-18 );

      % Keplerian + mean anomaly
      M = AstroKepler.true_anomaly_to_mean_anomaly( th, tc.K.e );
      dK = AstroDynamics.keplerian_eom( tc.K, M, T, mu );
      tc.verifySize( dK, [6 1] );
      [~,~,K1,~,M1] = AstroKepler.point_and_velocity_to_Equinoctial_and_Keplerian( P1, V1, mu );
      [~,~,K0,~,M0] = AstroKepler.point_and_velocity_to_Equinoctial_and_Keplerian( P0, V0, mu );
      fdK = [K1.a-K0.a; K1.e-K0.e; K1.i-K0.i; K1.Omega-K0.Omega; K1.omega-K0.omega; M1-M0]/(2*h);
      tc.verifyEqual( dK(1:3), fdK(1:3), 'RelTol', 1e-5, 'AbsTol', 1e-9 );
      tc.verifyEqual( dK(4), fdK(4), 'RelTol', 1e-5, 'AbsTol', 1e-9 );
      tc.verifyEqual( dK(5), fdK(5), 'RelTol', 1e-5, 'AbsTol', 1e-9 );

      % quaternionic: the elements (p,f,g,q,theta) have a gauge freedom (the ideal
      % frame), so only the Cartesian state and p are compared: advance the
      % elements along the rates and map them to the Cartesian state
      Q = AstroDynamics.point_and_velocity_to_quaternionic( P, V, mu );
      dQ = AstroDynamics.quaternionic_eom( Q, T, mu );
      tc.verifySize( dQ, [8 1] );
      names = fieldnames( Q );
      Qp = Q;  Qm = Q;
      for k = 1:8
        Qp.(names{k}) = Q.(names{k}) + h*dQ(k);
        Qm.(names{k}) = Q.(names{k}) - h*dQ(k);
      end
      [Pp,Vp] = AstroDynamics.quaternionic_to_point_and_velocity( Qp, mu );
      [Pm,Vm] = AstroDynamics.quaternionic_to_point_and_velocity( Qm, mu );
      tc.verifyEqual( (Pp - Pm)/(2*h), dX(1:3), 'RelTol', 1e-5, 'AbsTol', 1e-9 );
      tc.verifyEqual( (Vp - Vm)/(2*h), dX(4:6), 'RelTol', 1e-4, 'AbsTol', 1e-9 );
      Q1 = AstroDynamics.point_and_velocity_to_quaternionic( P1, V1, mu );
      Q0 = AstroDynamics.point_and_velocity_to_quaternionic( P0, V0, mu );
      tc.verifyEqual( dQ(1), (Q1.p - Q0.p)/(2*h), 'RelTol', 1e-5, 'AbsTol', 1e-9 );   % p is gauge independent
      % the norm of the quaternion is preserved
      qm = [Q.q0; Q.q1; Q.q2; Q.q3];
      tc.verifyEqual( qm'*dQ(4:7), 0, 'AbsTol', 1e-17 );
      % without perturbation only theta changes
      dQ0 = AstroDynamics.quaternionic_eom( Q, [0;0;0], mu );
      tc.verifyEqual( dQ0(1:7), zeros( 7, 1 ), 'AbsTol', 1e-14 );
      tc.verifyGreaterThan( dQ0(8), 0 );
    end

    function bad_arguments( tc )
      tc.verifyError( @() AstroDynamics.quaternion_to_rotation( [1;0;0] ), 'Astro:error' );
      tc.verifyError( @() AstroDynamicsMexWrapper( 'nope' ), 'Astro:error' );
    end

  end

end

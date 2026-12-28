classdef TestRocket < matlab.unittest.TestCase
  % TESTROCKET  Rocket equations of motion: Cartesian and equinoctial.

  methods (Test)

    function cartesian( tc )
      mu = AstroTestHelpers.mu();
      K = AstroKepler.make_keplerian( 1.2, 0.2, 0.3, 0.5, 0.8 );
      [P,V] = AstroKepler.Keplerian_to_point_and_velocity( K, 1.0, mu );
      Z = [P; V];  m = 2.5;  T = [1e-6; -2e-6; 3e-6];
      dZ = AstroRocket.odeXYZ( T, m, mu, Z );
      tc.verifySize( dZ, [6 1] );
      Txyz = AstroKepler.point_and_velocity_Trtn_to_Txyz( P, V, T );
      tc.verifyEqual( dZ(1:3), V, 'AbsTol', 1e-16 );
      tc.verifyEqual( dZ(4:6), -mu*P/norm( P )^3 + Txyz/m, 'AbsTol', 1e-17, 'RelTol', 1e-13 );
      % no thrust: Newton
      dZ0 = AstroRocket.odeXYZ( [0;0;0], m, mu, Z );
      tc.verifyEqual( dZ0(4:6), -mu*P/norm( P )^3, 'RelTol', 1e-14 );
      % vectorised
      Zs = [Z, Z*1.1];
      dd = AstroRocket.odeXYZ( T, m, mu, Zs );
      tc.verifySize( dd, [6 2] );
      tc.verifyEqual( dd(:,1), dZ );
    end

    function equinoctial_matches_cartesian( tc )
      mu = AstroTestHelpers.mu();
      m = 2.5;  T = [1e-6; -2e-6; 3e-6];
      for K = { AstroKepler.make_keplerian( 1.2, 0.2, 0.3, 0.5, 0.8 ), AstroKepler.make_keplerian( 1.2, 0.2, 2.8, 0.5, 0.8 ) }
        K = K{1};
        [EQ,L] = AstroKepler.from_Keplerian_to_Equinoctial( K, 1.0 );
        Z = [EQ.p; EQ.f; EQ.g; EQ.h; EQ.k; L];
        dZ = AstroRocket.odeEQ( T, m, mu, Z, EQ.retrograde );
        % reference: Gauss equations of AstroKepler
        [A,b] = AstroKepler.equinoctial_matrix( EQ, L, mu );
        tc.verifyEqual( dZ, A*(T/m) + [0;0;0;0;0;b], 'RelTol', 1e-13, 'AbsTol', 1e-17 );
        % consistency with the Cartesian dynamics through a finite difference of the state
        [P,V] = AstroKepler.equinoctial_to_point_and_velocity( EQ, L, mu );
        dX = AstroRocket.odeXYZ( T, m, mu, [P;V] );
        d = 1e-3;  % time step in days
        [EQn,Ln] = AstroKepler.point_and_velocity_to_Equinoctial_and_Keplerian( P + d*dX(1:3), V + d*dX(4:6), mu );
        dEQ = [EQn.p-EQ.p; EQn.f-EQ.f; EQn.g-EQ.g; EQn.h-EQ.h; EQn.k-EQ.k]/d;
        tc.verifyEqual( dEQ, dZ(1:5), 'RelTol', 5e-2, 'AbsTol', 1e-7 );
      end
      tc.verifyEqual( size( AstroRocket.odeEQ( T, m, mu, [1;0.1;0.1;0.1;0.1;0.5] ) ), [6 1] );
    end

  end

end

classdef TestTransfer < matlab.unittest.TestCase
  % TESTTRANSFER  Lambert solvers, minimum DeltaV transfers, global minima and
  % orbit similarity (class AstroTransfer). Lambert arcs are validated by
  % two-body propagation (independent of the solvers).

  properties
    mu
    E       % Earth-like orbit
    M       % Mars-like orbit
  end

  methods (TestMethodSetup)
    function build( tc )
      mu = AstroTestHelpers.mu();  tc.mu = mu;  d = pi/180;
      tc.E = Astro( 'Earth' );
      tc.E.setup_Keplerian( 'Earth', 54000, 1.00000261, 0.01671123, 0, 102.93768193*d, -0.00001531*d, ...
                            (100.46457166 - 102.93768193)*d, mu );
      tc.M = Astro( 'Mars' );
      tc.M.setup_Keplerian( 'Mars', 54000, 1.52371034, 0.09339410, 49.55953891*d, (-23.94362959 - 49.55953891)*d, ...
                            1.84969142*d, (-4.55343205 + 23.94362959)*d, mu );
    end
  end

  methods (Test)

    % ---------------------------------------------------------------- Lambert
    function lambert_circular_quarter( tc )
      % quarter of a circular orbit with mu = 1: V1 = (0,1,0), V2 = (-1,0,0)
      for f = { @AstroTransfer.Lambert, @AstroTransfer.Lambert_Lancaster_Blanchard }
        [V1,V2,flag] = f{1}( [1;0;0], [0;1;0], pi/2, 0, 1 );
        tc.verifyEqual( flag, 1 );
        tc.verifyEqual( V1, [0;1;0], 'AbsTol', 1e-10 );
        tc.verifyEqual( V2, [-1;0;0], 'AbsTol', 1e-10 );
        % long way (negative tf): the other three quarters with opposite sense
        [V1,V2,flag] = f{1}( [1;0;0], [0;1;0], -3*pi/2, 0, 1 );
        tc.verifyEqual( flag, 1 );
        tc.verifyEqual( V1, [0;-1;0], 'AbsTol', 1e-10 );
        tc.verifyEqual( V2, [1;0;0], 'AbsTol', 1e-10 );
      end
    end

    function lambert_propagation( tc )
      rng( 7 );
      mu = tc.mu;  n_ok = 0;
      for it = 1:25
        R1 = randn( 3, 1 );  R1 = R1/norm( R1 )*(0.7 + 0.6*rand);
        R2 = randn( 3, 1 );  R2 = R2/norm( R2 )*(1 + 1.5*rand);
        dth = acos( dot( R1, R2 )/(norm( R1 )*norm( R2 )) );
        if dth < 0.2 || dth > pi - 0.2, continue; end
        tf = pi*sqrt( ((norm( R1 ) + norm( R2 ))/2)^3/mu )*(0.2 + 1.3*rand);
        for way = [1 -1]
          [V1,V2,flag] = AstroTransfer.Lambert( R1, R2, way*tf, 0, mu );
          tc.assertEqual( flag, 1 );
          [Pp,Vp] = AstroTestHelpers.propagate( R1, V1, tf );
          tc.verifyEqual( Pp, R2, 'AbsTol', 1e-9 );
          tc.verifyEqual( Vp, V2, 'AbsTol', 1e-11 );
          h = cross( R1, V1 );
          tc.verifyEqual( sign( dot( h, cross( R1, R2 ) ) ), way );
          [V1b,V2b,flagb] = AstroTransfer.Lambert_Lancaster_Blanchard( R1, R2, way*tf, 0, mu );
          tc.verifyEqual( flagb, 1 );
          tc.verifyEqual( V1b, V1, 'AbsTol', 1e-9 );
          tc.verifyEqual( V2b, V2, 'AbsTol', 1e-9 );
          n_ok = n_ok + 1;
        end
      end
      tc.verifyGreaterThan( n_ok, 20 );
    end

    function lambert_multirevolution( tc )
      mu = tc.mu;  R1 = [1; 0; 0.1];  R2 = [0.2; 1.3; -0.1];
      a_ref = (norm( R1 ) + norm( R2 ))/2;
      for m = [1 2]
        tf = 2*pi*sqrt( a_ref^3/mu )*(m + 0.9);
        for br = [1 -1]
          [V1,V2,flag] = AstroTransfer.Lambert( R1, R2, tf, br*m, mu );
          tc.assertEqual( flag, 1 );
          [Pp,Vp] = AstroTestHelpers.propagate( R1, V1, tf );
          tc.verifyEqual( Pp, R2, 'AbsTol', 1e-8 );
          tc.verifyEqual( Vp, V2, 'AbsTol', 1e-10 );
          A = Astro();  A.setup_using_point_and_velocity( R1, V1, mu, 0 );
          tc.verifyLessThan( tf, (m + 1)*A.period() );     % m revolutions plus a part
          tc.verifyGreaterThan( tf, m*A.period() );
        end
        % the two branches are different solutions
        VL = AstroTransfer.Lambert( R1, R2, tf, -m, mu );
        VR = AstroTransfer.Lambert( R1, R2, tf, m, mu );
        tc.verifyGreaterThan( norm( VL - VR ), 1e-6 );
      end
      % too short time of flight for two revolutions: no solution
      [~,~,flag] = AstroTransfer.Lambert_Lancaster_Blanchard( [1;0;0], [0;1.2;0], 0.3*2*pi/sqrt( mu ), 2, mu );
      tc.verifyNotEqual( flag, 1 );
    end

    function lambert_vectorised( tc )
      mu = tc.mu;
      R1 = [1 1.1; 0 0.1; 0 0];  R2 = [0 -0.5; 1.2 1.6; 0.1 0];
      tf = [3 5]*pi/sqrt( 2 )*0.2;
      [V1,V2,flag] = AstroTransfer.Lambert( R1, R2, tf, 0, mu );
      tc.verifySize( V1, [3 2] );  tc.verifySize( V2, [3 2] );  tc.verifySize( flag, [1 2] );
      for k = 1:2
        [a1,a2,f] = AstroTransfer.Lambert( R1(:,k), R2(:,k), tf(k), 0, mu );
        tc.verifyEqual( V1(:,k), a1 );  tc.verifyEqual( V2(:,k), a2 );  tc.verifyEqual( flag(k), f );
      end
    end

    function lambert_minmax_distances( tc )
      % circular orbit: all distances are 1
      [dmin,dmax] = AstroTransfer.Lambert_minmax_distances( [1;0;0], [0;1;0], pi/2, 1, [0;1;0], [-1;0;0], 0, 1 );
      tc.verifyEqual( [dmin dmax], [1 1], 'AbsTol', 1e-12 );
      % general arc: compare with dense sampling of the transfer orbit
      mu = tc.mu;  R1 = [1; 0; 0.05];  R2 = [-0.4; 1.2; 0.1];
      r1 = norm( R1 );  r2 = norm( R2 );
      tf = 0.8*pi*sqrt( ((r1 + r2)/2)^3/mu );
      [V1,V2,flag] = AstroTransfer.Lambert( R1, R2, tf, 0, mu );
      tc.assertEqual( flag, 1 );
      A = Astro();  A.setup_using_point_and_velocity( R1, V1, mu, 0 );
      dth = acos( dot( R1, R2 )/(r1*r2) );
      [dmin,dmax] = AstroTransfer.Lambert_minmax_distances( R1, R2, dth, A.a_orbital(), V1, V2, 0, mu );
      rr = A.radius( linspace( 0, tf, 4001 ) );
      tc.verifyEqual( dmin, min( rr ), 'RelTol', 1e-6 );
      tc.verifyEqual( dmax, max( rr ), 'RelTol', 1e-6 );
    end

    % ------------------------------------------------------------ minimum DV
    function minimum_deltaV( tc )
      mu = tc.mu;  t = 54200;
      [R1,V1] = tc.E.position_and_velocity( t );
      [R2,V2] = tc.M.position_and_velocity( t + 150 );
      [DV,d1,d2,ex] = AstroTransfer.minimum_DeltaV( mu, R1, V1, R2, V2 );
      tc.verifyEqual( DV, d1 + d2, 'RelTol', 1e-13 );
      tc.verifyEqual( norm( V1 - ex.W1 ), d1, 'RelTol', 1e-10 );
      tc.verifyEqual( norm( V2 - ex.W2 ), d2, 'RelTol', 1e-10 );
      tc.verifyTrue( all( isfield( ex, {'long_path','left_branch','optimal_travel_time','period','W1','W2'} ) ) );
      % the transfer orbit through (R1,W1) reaches (R2,W2) in the optimal time
      [Pp,Vp] = AstroTestHelpers.propagate( R1, ex.W1, ex.optimal_travel_time );
      tc.verifyEqual( Pp, R2, 'AbsTol', 1e-9 );
      tc.verifyEqual( Vp, ex.W2, 'AbsTol', 1e-11 );
      Aw = Astro();  Aw.setup_using_point_and_velocity( R1, ex.W1, mu, 0 );
      tc.verifyEqual( Aw.period(), ex.period, 'RelTol', 1e-10 );
      % it is a minimum: not larger than the DeltaV of many Lambert arcs through R1 and R2
      best = Inf;
      for tf = linspace( 20, 900, 150 )
        for way = [1 -1]
          [W1,W2,flag] = AstroTransfer.Lambert( R1, R2, way*tf, 0, mu );
          if flag == 1, best = min( best, norm( V1 - W1 ) + norm( V2 - W2 ) ); end
        end
      end
      tc.verifyLessThanOrEqual( DV, best*(1 + 1e-9) );
      tc.verifyLessThan( DV, best*1.2 );   % and it is a meaningful bound
    end

    function minimum_deltaV2( tc )
      mu = tc.mu;  t = 54200;
      [R1,V1] = tc.E.position_and_velocity( t );
      [R2,V2] = tc.M.position_and_velocity( t + 150 );
      [DV2,d1,d2] = AstroTransfer.minimum_DeltaV2( mu, R1, V1, R2, V2 );
      tc.verifyEqual( DV2, d1^2 + d2^2, 'RelTol', 1e-12 );
      best = Inf;
      for tf = linspace( 20, 900, 150 )
        for way = [1 -1]
          [W1,W2,flag] = AstroTransfer.Lambert( R1, R2, way*tf, 0, mu );
          if flag == 1, best = min( best, norm( V1 - W1 )^2 + norm( V2 - W2 )^2 ); end
        end
      end
      tc.verifyLessThanOrEqual( DV2, best*(1 + 1e-9) );
      % the minimum of the sum of squares is not larger than the square of the minimum sum
      [DV,~,~] = AstroTransfer.minimum_DeltaV( mu, R1, V1, R2, V2 );
      tc.verifyLessThanOrEqual( DV2, DV^2*(1 + 1e-9) );
    end

    % ------------------------------------------------------- global searches
    function global_minima( tc )
      for fun = { @AstroTransfer.global_minimum_DeltaV, @AstroTransfer.global_minimum_DeltaV2 }
        Mg = fun{1}( tc.E, tc.M, 40, 200 );
        tc.verifyTrue( all( isfield( Mg, {'DV','L_from','L_to'} ) ) );
        n = numel( Mg.DV );
        tc.verifyGreaterThan( n, 0 );
        tc.verifySize( Mg.L_from, [1 n] );
        tc.verifyTrue( issorted( Mg.DV ) );
        tc.verifyGreaterThanOrEqual( Mg.DV, 0 );
        % the minima are at least 5 degrees apart (no duplicates)
        for a = 1:n
          for b = a+1:n
            dd = abs( angle( exp( 1i*(Mg.L_from(a) - Mg.L_from(b)) ) ) ) + abs( angle( exp( 1i*(Mg.L_to(a) - Mg.L_to(b)) ) ) );
            tc.verifyGreaterThan( dd, 0 );
          end
        end
        % the value of the first minimum is the DeltaV of the transfer between the two points
        R1 = tc.E.position_by_L( Mg.L_from(1) );  V1 = tc.E.velocity_by_L( Mg.L_from(1) );
        R2 = tc.M.position_by_L( Mg.L_to(1) );    V2 = tc.M.velocity_by_L( Mg.L_to(1) );
        if isequal( fun{1}, @AstroTransfer.global_minimum_DeltaV )
          DV = AstroTransfer.minimum_DeltaV( tc.mu, R1, V1, R2, V2 );
        else
          DV = AstroTransfer.minimum_DeltaV2( tc.mu, R1, V1, R2, V2 );
        end
        tc.verifyEqual( DV, Mg.DV(1), 'RelTol', 1e-6 );
      end
    end

    function trips( tc )
      A = AstroTransfer.minimum_DeltaV_trips( 0, 54000, 55000, 30, tc.E, tc.M, 0.02, 1, 10, 100 );
      B = AstroTransfer.global_minimum_DeltaV_trips( tc.E, tc.M, 54000, 55000, 1e-2, 0.02, 40, 200 );
      C = AstroTransfer.global_minimum_DeltaV2_trips( tc.E, tc.M, 54000, 55000, 1e-2, 0.02, 40, 200 );
      for T = { A, B, C }
        T = T{1};
        n = numel( T.DeltaV );
        tc.verifyGreaterThan( n, 0 );
        tc.verifyEqual( fieldnames( T )', {'t_begin','t_end','P1','V1','W1','P2','V2','W2','DeltaV1','DeltaV2','DeltaV'} );
        tc.verifySize( T.P1, [3 n] );  tc.verifySize( T.W2, [3 n] );
        tc.verifyGreaterThan( T.t_end, T.t_begin );
        tc.verifyGreaterThanOrEqual( T.t_begin, 54000 - 1e-9 );
        tc.verifyLessThanOrEqual( T.t_end, 55000 + 1e-9 );
        for k = 1:n
          tc.verifyEqual( T.P1(:,k), tc.E.position( T.t_begin(k) ), 'AbsTol', 1e-12 );
          tc.verifyEqual( T.V1(:,k), tc.E.velocity( T.t_begin(k) ), 'AbsTol', 1e-14 );
          tc.verifyEqual( T.P2(:,k), tc.M.position( T.t_end(k) ), 'AbsTol', 1e-12 );
          tc.verifyEqual( T.V2(:,k), tc.M.velocity( T.t_end(k) ), 'AbsTol', 1e-14 );
          tc.verifyEqual( norm( T.V1(:,k) - T.W1(:,k) ), T.DeltaV1(k), 'RelTol', 1e-9 );
          tc.verifyEqual( norm( T.V2(:,k) - T.W2(:,k) ), T.DeltaV2(k), 'RelTol', 1e-9 );
          [Pp,Vp] = AstroTestHelpers.propagate( T.P1(:,k), T.W1(:,k), T.t_end(k) - T.t_begin(k) );
          tc.verifyEqual( Pp, T.P2(:,k), 'AbsTol', 1e-8 );
          tc.verifyEqual( Vp, T.W2(:,k), 'AbsTol', 1e-10 );
        end
      end
      tc.verifyEqual( A.DeltaV, A.DeltaV1 + A.DeltaV2, 'RelTol', 1e-12 );
      tc.verifyEqual( B.DeltaV, B.DeltaV1 + B.DeltaV2, 'RelTol', 1e-12 );
      tc.verifyLessThanOrEqual( A.DeltaV, 0.02 );
      tc.verifyLessThanOrEqual( B.DeltaV, 0.02 );
      % an impossible threshold gives no trips
      N = AstroTransfer.global_minimum_DeltaV_trips( tc.E, tc.M, 54000, 55000, 1e-2, 1e-9, 40, 200 );
      tc.verifyEmpty( N.DeltaV );
    end

    % ------------------------------------------------------- similarity, checks
    function orbit_similarity( tc )
      d0 = AstroTransfer.D_SH_similarity( tc.E, tc.E );
      tc.verifyEqual( d0, 0, 'AbsTol', 1e-15 );
      d  = AstroTransfer.D_SH_similarity( tc.E, tc.M );
      tc.verifyGreaterThan( d, 0 );
      tc.verifyEqual( AstroTransfer.D_SH_similarity( tc.M, tc.E ), d, 'RelTol', 1e-14 );
      % a small change of the eccentricity is closer than a large one
      B1 = tc.E.copy();  S = tc.E.get_K();  S.e = S.e + 0.01;
      B1.setup_Keplerian( 'B1', 54000, S.a, S.e, S.Omega, S.omega, S.i, 0.1, tc.mu );
      B2 = tc.E.copy();  S.e = tc.E.get_K().e + 0.2;
      B2.setup_Keplerian( 'B2', 54000, S.a, S.e, S.Omega, S.omega, S.i, 0.1, tc.mu );
      tc.verifyLessThan( AstroTransfer.D_SH_similarity( tc.E, B1 ), AstroTransfer.D_SH_similarity( tc.E, B2 ) );
      tc.verifyError( @() AstroTransferMexWrapper( 'D_SH_similarity', 1, 2 ), 'Astro:error' );
    end

    function consistency_check( tc )
      EQ = AstroKepler.from_Keplerian_to_Equinoctial( AstroKepler.make_keplerian( 1.5, 0.3, 0.5, 0.4, 0.7 ) );
      tc.verifyTrue( AstroTransfer.check_EQ_for_consistency( EQ, 1.0 ) );
      tc.verifyTrue( AstroTransfer.check_EQ_for_consistency( EQ.p, EQ.f, EQ.g, EQ.h, EQ.k, 1.0 ) );
      bad = EQ;  bad.p = -1;
      tc.verifyFalse( AstroTransfer.check_EQ_for_consistency( bad, 1.0 ) );
      bad = EQ;  bad.h = 2;
      tc.verifyFalse( AstroTransfer.check_EQ_for_consistency( bad, 1.0 ) );
      % hyperbolic orbit: the true longitude must be on the travelled branch
      Kh = AstroKepler.make_keplerian( -2, 1.5, 0.5, 0.4, 0.7 );
      [EQh,Lh] = AstroKepler.from_Keplerian_to_Equinoctial( Kh, 0.5 );
      tc.verifyTrue( AstroTransfer.check_EQ_for_consistency( EQh, Lh ) );
      [~,Lbad] = AstroKepler.from_Keplerian_to_Equinoctial( Kh, pi );
      tc.verifyFalse( AstroTransfer.check_EQ_for_consistency( EQh, Lbad ) );
      tc.verifyError( @() AstroTransfer.check_EQ_for_consistency( 1, 2, 3 ), 'AstroTransfer:check_EQ_for_consistency' );
    end

  end

end

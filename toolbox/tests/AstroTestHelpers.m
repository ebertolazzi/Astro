classdef AstroTestHelpers
  % ASTROTESTHELPERS  Reference computations (independent of the C++ library)
  % and test data shared by the test classes of the toolbox.

  methods (Static)

    function mu = mu()
      % gravitational parameter of the Sun [UA^3/day^2] (literal value)
      mu = 1.32712440018e11 * (1/1.49597870691e8)^3 * 86400^2;
    end

    function E = kepler_E( M, e )
      % solve E - e sin(E) = M by Newton (elliptic)
      E = M + e.*sin( M );
      for k = 1:60
        E = E - (E - e.*sin( E ) - M) ./ (1 - e.*cos( E ));
      end
    end

    function H = kepler_H( M, e )
      % solve e sinh(H) - H = M by Newton (hyperbolic)
      H = asinh( M/e );
      for k = 1:80
        H = H - (e.*sinh( H ) - H - M) ./ (e.*cosh( H ) - 1);
      end
    end

    function R = rot313( Omega, i, omega )
      % rotation perifocal -> inertial
      cO = cos( Omega ); sO = sin( Omega ); ci = cos( i ); si = sin( i ); cw = cos( omega ); sw = sin( omega );
      R = [ cO*cw - sO*sw*ci, -cO*sw - sO*cw*ci,  sO*si;
            sO*cw + cO*sw*ci, -sO*sw + cO*cw*ci, -cO*si;
            sw*si,             cw*si,             ci ];
    end

    function [P,V] = ref_state( K, M, mu )
      % Cartesian state from the Keplerian elements K (struct) and the mean anomaly M
      a = K.a; e = K.e;
      if e < 1
        E = AstroTestHelpers.kepler_E( M, e );
        b = a*sqrt( 1 - e^2 );
        n = sqrt( mu/a^3 );
        r = a*(1 - e*cos( E ));
        xp = a*(cos( E ) - e);       yp = b*sin( E );
        vx = -a^2*n*sin( E )/r;      vy = a*b*n*cos( E )/r;
      else
        H = AstroTestHelpers.kepler_H( M, e );
        b = -a*sqrt( e^2 - 1 );
        n = sqrt( mu/(-a)^3 );
        r = a*(1 - e*cosh( H ));
        xp = a*(cosh( H ) - e);      yp = b*sinh( H );
        % x = a(cosh H - e), y = b sinh H with a<0, b<0 in this convention: differentiate with H' = n/(e cosh H - 1)
        Hd = n/(e*cosh( H ) - 1);
        vx = a*sinh( H )*Hd;         vy = b*cosh( H )*Hd;
      end
      R = AstroTestHelpers.rot313( K.Omega, K.i, K.omega );
      P = R*[xp; yp; 0];
      V = R*[vx; vy; 0];
    end

    function S = elliptic()
      % a prograde inclined elliptic orbit
      S = struct( 'name', 'Test', 't0', 54000, 'a', 1.5, 'e', 0.3, 'Omega', 0.4, 'omega', 0.7, 'i', 0.5, 'M0', 0.9, ...
                  'muS', AstroTestHelpers.mu() );
    end

    function S = hyperbolic()
      S = struct( 'name', 'Hyp', 't0', 54000, 'a', -2.0, 'e', 1.5, 'Omega', 0.4, 'omega', 0.7, 'i', 0.5, 'M0', 0.3, ...
                  'muS', AstroTestHelpers.mu() );
    end

    function S = retrograde()
      S = AstroTestHelpers.elliptic();
      S.name = 'Retro'; S.i = 2.6;
    end

    function A = make_astro( S )
      A = Astro( S.name );
      A.setup_Keplerian( S );
    end

    function D = eq_data( A )
      % struct accepted by Astro.setup_Equinoctial for the orbit of A
      EQ = A.get_EQ();
      D = struct( 'name', A.name(), 't0', A.t0_orbital(), 'p', EQ.p, 'f', EQ.f, 'g', EQ.g, 'h', EQ.h, 'k', EQ.k, ...
                  'retrograde', EQ.retrograde, 'L', A.L0_orbital(), 'muS', A.get_muS() );
    end

    function J = fd_jacobian( D, fun, h )
      % central finite difference of fun(Astro) with respect to (p,f,g,h,k,L)
      if nargin < 3, h = 1e-6; end
      names = {'p','f','g','h','k','L'};
      B = Astro();
      for c = 1:6
        Dp = D; Dp.(names{c}) = D.(names{c}) + h; B.setup_Equinoctial( Dp ); fp = fun( B );
        Dm = D; Dm.(names{c}) = D.(names{c}) - h; B.setup_Equinoctial( Dm ); fm = fun( B );
        J(:,c) = (fp(:) - fm(:))/(2*h); %#ok<AGROW>
      end
    end

    function d = fd( f, x, h )
      d = (f( x + h ) - f( x - h ))/(2*h);
    end

    function [P,V] = propagate( R, V0, dt )
      % two-body propagation with the class Astro
      A = Astro();
      A.setup_using_point_and_velocity( R, V0, AstroTestHelpers.mu(), 0 );
      [P,V] = A.position_and_velocity( dt );
    end

  end

end

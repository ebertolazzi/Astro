function [P,names] = solar_system_planets( muS )
% SOLAR_SYSTEM_PLANETS  Astro objects of the planets of the solar system.
%
%   [P,names] = solar_system_planets( muS )
%
% Mean Keplerian elements at the epoch J2000 (MJD 51544.5) from the JPL table
% https://ssd.jpl.nasa.gov/planets/approx_pos.html (Standish), valid
% 1800-2050 AD. muS is the gravitational parameter of the Sun in the units
% of the problem (lengths in UA; e.g. AstroUnits.muSun_UA3DAY2 for days).
% P is a cell array of Astro objects, names the cell array of their names.
% Used by the example scripts.
  names = { 'Mercury', 'Venus', 'Earth', 'Mars', 'Jupiter', 'Saturn', 'Uranus', 'Neptune', 'Pluto' };
  %        a            e           i(deg)       L(deg)        long.peri(deg) long.node(deg)
  T = [ 0.38709927  0.20563593   7.00497902  252.25032350   77.45779628   48.33076593;
        0.72333566  0.00677672   3.39467605  181.97909950  131.60246718   76.67984255;
        1.00000261  0.01671123  -0.00001531  100.46457166  102.93768193    0.0       ;
        1.52371034  0.09339410   1.84969142   -4.55343205  -23.94362959   49.55953891;
        5.20288700  0.04838624   1.30439695   34.39644051   14.72847983  100.47390909;
        9.53667594  0.05386179   2.48599187   49.95424423   92.59887831  113.66242448;
       19.18916464  0.04725744   0.77263783  313.23810451  170.95427630   74.01692503;
       30.06992276  0.00859048   1.77004347  -55.12002969   44.96476227  131.78422574;
       39.48211675  0.24882730  17.14001206  238.92903833  224.06891629  110.30393684 ];
  d2r = pi/180;
  P   = cell( 1, numel( names ) );
  for k = 1:numel( names )
    data = struct( 'name', names{k}, 't0', AstroUnits.J2000_MJD, 'muS', muS, 'a', T(k,1), 'e', T(k,2), 'i', T(k,3)*d2r, ...
                   'Omega', T(k,6)*d2r, 'omega', (T(k,5) - T(k,6))*d2r, 'M0', (T(k,4) - T(k,5))*d2r );
    P{k} = Astro( data );
  end
end

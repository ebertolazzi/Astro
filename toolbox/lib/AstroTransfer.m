% ASTROTRANSFER  Lambert problem and minimum DeltaV transfers.
%
% Static functions wrapping the transfer functions of include/Astro.hh:
% Lambert solvers, minimum DeltaV and DeltaV^2 transfers between two states or
% two bodies (Astro objects), global minima over the orbits and consistency
% check of the equinoctial elements. Example:
%
%   [V1,V2,flag] = AstroTransfer.Lambert( [1;0;0], [0;1;0], 0.7, 0, 1 );
%
% Lists of results (minimum_DeltaV_trip and DV_collect of the C++ library) are
% returned as structs of arrays with one column for each item.
%
% See also Astro, AstroKepler.
%

% Part of the MATLAB toolbox of Astro (https://github.com/ebertolazzi/Astro)
% Copyright (c) Enrico Bertolazzi 2016-2026. All rights reserved.
% See the file license.txt for more details.

classdef AstroTransfer

  methods (Static)

    function [V1,V2,flag] = Lambert( R1, R2, tf, m, muC )
      % LAMBERT  Solve the Lambert problem (Izzo/Gooding).
      %
      %   [V1,V2,flag] = AstroTransfer.Lambert( R1, R2, tf, m, muC )
      %
      % R1, R2: positions at departure and arrival (3 x N); tf: time of flight
      % (a negative value selects the long way); m: number of complete
      % revolutions (a negative value selects the left branch); muC:
      % gravitational parameter of the central body. V1, V2 are the velocities
      % at R1 and R2 (3 x N), flag is +1 on success, -1 if the problem has no
      % solution, -2 if the iteration failed. Units are arbitrary but
      % consistent.
      [V1,V2,flag] = AstroTransferMexWrapper( 'Lambert', R1, R2, tf, m, muC );
    end
    % - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
    function [V1,V2,flag] = Lambert_Lancaster_Blanchard( R1, R2, tf, m, muC )
      % LAMBERT_LANCASTER_BLANCHARD  Solve the Lambert problem (Lancaster-Blanchard with Gooding's initial values).
      %
      %   [V1,V2,flag] = AstroTransfer.Lambert_Lancaster_Blanchard( R1, R2, tf, m, muC )
      %
      % R1, R2: positions at departure and arrival (3 x N); tf: time of flight
      % (a negative value selects the long way); m: number of complete
      % revolutions (a negative value selects the left branch); muC:
      % gravitational parameter of the central body. V1, V2 are the velocities
      % at R1 and R2 (3 x N), flag is +1 on success, -1 if the problem has no
      % solution, -2 if the iteration failed.
      [V1,V2,flag] = AstroTransferMexWrapper( 'Lambert_Lancaster_Blanchard', R1, R2, tf, m, muC );
    end
    % - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
    function [dmin,dmax] = Lambert_minmax_distances( R1, R2, dth, a, V1, V2, m, muC )
      % LAMBERT_MINMAX_DISTANCES  Minimum and maximum distance from the central body along a Lambert arc.
      %
      %   [dmin,dmax] = AstroTransfer.Lambert_minmax_distances( R1, R2, dth, a, V1, V2, m, muC )
      %
      % R1, R2: end points (3 x N); dth: turn angle [rad] (|dth|>pi means long
      % way); a: semi-major axis of the transfer orbit; V1, V2: velocities at
      % the end points (3 x N); m: number of revolutions; muC: gravitational
      % parameter. The distances |R1| and |R2| are computed from R1 and R2. The
      % maximum is +Inf when the apoapsis bounds a parabolic or hyperbolic arc.
      [dmin,dmax] = AstroTransferMexWrapper( 'Lambert_minmax_distances', R1, R2, dth, a, V1, V2, m, muC );
    end
    % - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
    function [DV,DeltaV1,DeltaV2,extra] = minimum_DeltaV( mu, R1, V1, R2, V2 )
      % MINIMUM_DELTAV  Minimum of |DeltaV1|+|DeltaV2| over the two-impulse transfers (free time).
      %
      %   [DV,DeltaV1,DeltaV2,extra] = AstroTransfer.minimum_DeltaV( mu, R1, V1, R2, V2 )
      %
      % State (R1,V1) on the departure orbit and (R2,V2) on the arrival orbit
      % (3 x N), mu gravitational parameter. DV is the minimum (+Inf if none is
      % found), DeltaV1 and DeltaV2 the impulses (NaN if none). extra is a
      % struct with long_path, left_branch, optimal_travel_time, period, W1 and
      % W2 (velocities of the transfer orbit at R1 and R2: the impulses are
      % V1-W1 and V2-W2). Reference: Zhang, Zhou, Mortari, Celest. Mech. Dyn.
      % Astron. 110 (2011).
      [DV,DeltaV1,DeltaV2,extra] = AstroTransferMexWrapper( 'minimum_DeltaV', mu, R1, V1, R2, V2 );
    end
    % - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
    function [DV2,DeltaV1,DeltaV2] = minimum_DeltaV2( mu, R1, V1, R2, V2 )
      % MINIMUM_DELTAV2  Minimum of |DeltaV1|^2+|DeltaV2|^2 over the two-impulse transfers.
      %
      %   [DV2,DeltaV1,DeltaV2] = AstroTransfer.minimum_DeltaV2( mu, R1, V1, R2, V2 )
      %
      % Same arguments as minimum_DeltaV. DV2 is the minimum of the sum of the
      % squares (+Inf if none). Reference: Avendano, Mortari, Celest. Mech.
      % Dyn. Astron. 106 (2010).
      [DV2,DeltaV1,DeltaV2] = AstroTransferMexWrapper( 'minimum_DeltaV2', mu, R1, V1, R2, V2 );
    end
    % - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
    function trips = minimum_DeltaV_trips( who, t_begin, t_end, delta_t, from, to, max_accepted_DV, day_tolerance, day_equal, max_subiter )
      % MINIMUM_DELTAV_TRIPS  Best two-impulse transfers between two bodies in a time window.
      %
      %   trips = AstroTransfer.minimum_DeltaV_trips( who, t_begin, t_end, delta_t, from, to, ...
      %                                               max_accepted_DV, day_tolerance, day_equal, max_subiter )
      %
      % who: -1 minimize the first impulse, +1 the last one, 0 the sum;
      % [t_begin,t_end]: time window; delta_t: granularity of the search; from,
      % to: Astro objects (departure and arrival bodies); max_accepted_DV:
      % trips costing more are discarded; day_tolerance: tolerance of the
      % pattern search; day_equal: trips closer than this in departure and
      % arrival time are duplicates; max_subiter: maximum number of pattern-
      % search iterations. trips is a struct of arrays (one column for each
      % trip) with the fields t_begin, t_end, P1, V1, W1, P2, V2, W2, DeltaV1,
      % DeltaV2, DeltaV (minimum_DeltaV_trip of the C++ library).
      trips = AstroTransferMexWrapper( 'minimum_DeltaV_trips', who, t_begin, t_end, delta_t, from.obj_handle(), to.obj_handle(), ...
                                        max_accepted_DV, day_tolerance, day_equal, max_subiter );
    end
    % - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
    function M = global_minimum_DeltaV( from, to, TABLE_SIZE, HJ_max_iter )
      % GLOBAL_MINIMUM_DELTAV  Local minima of the DeltaV over the true longitudes of two orbits.
      %
      %   M = AstroTransfer.global_minimum_DeltaV( from, to, TABLE_SIZE, HJ_max_iter )
      %
      % Global minima of the DeltaV as a function of the true longitudes
      % (L_from,L_to) of the departure and arrival orbits, independently of the
      % time. from, to: Astro objects; a table of TABLE_SIZE x TABLE_SIZE
      % values is computed, its local minima are refined with a Hooke-Jeeves
      % pattern search (at most HJ_max_iter iterations) and the duplicates
      % (longitudes closer than 5 degrees) are removed. M is a struct of arrays
      % (DV_collect of the C++ library) sorted by increasing DV, with the
      % fields DV (value at the minimum), L_from and L_to [rad].
      M = AstroTransferMexWrapper( 'global_minimum_DeltaV', from.obj_handle(), to.obj_handle(), TABLE_SIZE, HJ_max_iter );
    end
    % - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
    function trips = global_minimum_DeltaV_trips( from, to, t_begin, t_end, t_tolerance, max_accepted_DV, TABLE_SIZE, HJ_max_iter )
      % GLOBAL_MINIMUM_DELTAV_TRIPS  Trips of minimum DeltaV between two bodies in a time window.
      %
      %   trips = AstroTransfer.global_minimum_DeltaV_trips( from, to, t_begin, t_end, t_tolerance, ...
      %                                        max_accepted_DV, TABLE_SIZE, HJ_max_iter )
      %
      % from, to: Astro objects; [t_begin,t_end]: time window; t_tolerance:
      % tolerance in time; max_accepted_DV: trips costing more are discarded;
      % TABLE_SIZE, HJ_max_iter: as in global_minimum_DeltaV. trips is the
      % struct of arrays described in minimum_DeltaV_trips.
      trips = AstroTransferMexWrapper( 'global_minimum_DeltaV_trips', from.obj_handle(), to.obj_handle(), t_begin, t_end, t_tolerance, ...
                                        max_accepted_DV, TABLE_SIZE, HJ_max_iter );
    end
    % - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
    function M = global_minimum_DeltaV2( from, to, TABLE_SIZE, HJ_max_iter )
      % GLOBAL_MINIMUM_DELTAV2  Local minima of the DeltaV^2 over the true longitudes of two orbits.
      %
      %   M = AstroTransfer.global_minimum_DeltaV2( from, to, TABLE_SIZE, HJ_max_iter )
      %
      % Global minima of the DeltaV^2 (DV is the sum of the squares) as a
      % function of the true longitudes (L_from,L_to) of the departure and
      % arrival orbits, independently of the time. from, to: Astro objects; a
      % table of TABLE_SIZE x TABLE_SIZE values is computed, its local minima
      % are refined with a Hooke-Jeeves pattern search (at most HJ_max_iter
      % iterations) and the duplicates (longitudes closer than 5 degrees) are
      % removed. M is a struct of arrays (DV_collect of the C++ library) sorted
      % by increasing DV, with the fields DV (value at the minimum), L_from and
      % L_to [rad].
      M = AstroTransferMexWrapper( 'global_minimum_DeltaV2', from.obj_handle(), to.obj_handle(), TABLE_SIZE, HJ_max_iter );
    end
    % - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
    function trips = global_minimum_DeltaV2_trips( from, to, t_begin, t_end, t_tolerance, max_accepted_DV, TABLE_SIZE, HJ_max_iter )
      % GLOBAL_MINIMUM_DELTAV2_TRIPS  Trips of minimum DeltaV^2 between two bodies in a time window.
      %
      %   trips = AstroTransfer.global_minimum_DeltaV2_trips( from, to, t_begin, t_end, t_tolerance, ...
      %                                        max_accepted_DV, TABLE_SIZE, HJ_max_iter )
      %
      % from, to: Astro objects; [t_begin,t_end]: time window; t_tolerance:
      % tolerance in time; max_accepted_DV: trips costing more are discarded;
      % TABLE_SIZE, HJ_max_iter: as in global_minimum_DeltaV2. trips is the
      % struct of arrays described in minimum_DeltaV_trips.
      trips = AstroTransferMexWrapper( 'global_minimum_DeltaV2_trips', from.obj_handle(), to.obj_handle(), t_begin, t_end, t_tolerance, ...
                                        max_accepted_DV, TABLE_SIZE, HJ_max_iter );
    end
    % - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
    function d = D_SH_similarity( a, b )
      % D_SH_SIMILARITY  Square of the orbital similarity distance (Southworth-Hawkins type) of two orbits.
      %
      %   d = AstroTransfer.D_SH_similarity( a, b )
      %
      % a, b: Astro objects. d is the SQUARE of the distance D_SH (Southworth-
      % Hawkins type criterion, with the semi-major axis in place of the
      % perihelion distance); it is zero for identical orbits.
      d = AstroTransferMexWrapper( 'D_SH_similarity', a.obj_handle(), b.obj_handle() );
    end
    % - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
    function ok = check_EQ_for_consistency( varargin )
      % CHECK_EQ_FOR_CONSISTENCY  Check equinoctial elements and true longitude for consistency.
      %
      %   ok = AstroTransfer.check_EQ_for_consistency( EQ, L )
      %   ok = AstroTransfer.check_EQ_for_consistency( p, f, g, h, k, L )
      %
      % True if p>0, h^2+k^2<1 and, for hyperbolic orbits (e>1), the true
      % longitude L is on the branch actually travelled. EQ is a struct with
      % the equinoctial elements (fields can be vectors).
      if nargin == 2
        ok = AstroTransferMexWrapper( 'check_EQ_for_consistency', varargin{1}, varargin{2} );
      elseif nargin == 6
        EQ = struct( 'p', varargin{1}, 'f', varargin{2}, 'g', varargin{3}, 'h', varargin{4}, 'k', varargin{5}, 'retrograde', false );
        ok = AstroTransferMexWrapper( 'check_EQ_for_consistency', EQ, varargin{6} );
      else
        error( 'AstroTransfer:check_EQ_for_consistency', 'expected (EQ,L) or (p,f,g,h,k,L)' );
      end
    end

  end

end

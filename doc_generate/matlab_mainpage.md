# Astro MATLAB toolbox {#mainpage}

The toolbox wraps the C++ class `AstroLib::Astro` in the MATLAB handle class
`Astro`; each method calls the MEX function `AstroMexWrapper`.

| Function / class | Purpose |
|------------------|---------|
| Astro            | body on a Keplerian orbit: setup from Keplerian or equinoctial elements or from position and velocity, state at time `t`, anomalies, frames, gradients and Jacobians |
| load_asteroids   | read a list of asteroids (Keplerian elements) and return a cell array of `Astro` objects |

```{matlab}
E = Astro();
E.setup_Keplerian( struct( 'name','Earth', 't0',0, 'a',1, 'e',0.0167, ...
                           'i',0, 'Omega',0, 'omega',1.796, 'M0',0, ...
                           'muS', 2.959122082855911e-4 ) );
t = linspace( 0, 365, 400 );
P = E.position( t );          % 3 x N positions [AU]
plot3( P(1,:), P(2,:), P(3,:) );
```

The tests in `toolbox/tests` (`solar_system.m`, `test_LamberMindeltaV.m`,
`test_*_jacobian.m`, ...) are complete examples.

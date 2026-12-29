# speed-switching

MATLAB simulation of a five-link biped that changes walking speed by switching among exponentially stable periodic gaits. The method follows Veer et al., CDC 2017.

## Run

Open MATLAB in the repo root and run `simulation_speed_switching.m`. Set the desired speeds in that file. The biped reaches each speed by switching among periodic orbits designed for different speeds.

## Data

- `Fixed_Point_Lib/fp_F=0/fps_lib_coarse.mat` holds 79 exponentially stable gaits, one per row. Column 1 is the nominal speed in m/s. Column 2 generates the gait's control parameters through G, described below. Columns 3 to 12 hold the fixed point, which is the state at the start of the swing phase. Column 13 holds zeta*, defined in Section III of Veer et al., CDC 2017. The last column holds the lowest zeta for which the state stays in the orbit's basin of attraction on the zero dynamics manifold.
- `fixedpointforfivelink/Switching_Control/fixed_point_F=0_time_beta_jacobian.mat` holds the Jacobian of average speed with respect to the control parameters beta. Equation 22 of Veer et al., CDC 2017 pseudo-inverts it. `simulation_speed_switching.m` calls it G.

## Third-party code

`colormapline/` is by Matthias Hunstig under a BSD license. See `colormapline/license.txt`.

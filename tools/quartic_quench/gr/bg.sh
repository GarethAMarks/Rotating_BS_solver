#!/bin/bash
# bg.sh NAME m lam omega init Nr Nth : one GR star, restarted from init
D=$PWD/$1; mkdir -p $D; cd $D; [ -f done ] && exit 0
cat > rotating_bs.par <<P
sequence_mode = rotating
potential = repulsive
matter = scalar
m_azimuthal = $2
Nr = ${6:-300}
Ntheta = ${7:-31}
radial_grid = adaptive
radial_scale = 5
radial_scale_min_mass = 0.03
radial_log_fraction = 0.6
radial_cluster_fraction = 0
kappa_target = 25.132741228718345
delta_omega = 0.005
first_law_tol = 0.02
wall_resolution_tol = 0.5
max_newton_iters = 40
lambda_rep = $3
omega_target = $4
continuation_mode = omega
rot_omega_stop = $4
light_rings = 1
ergoregion = 1
init_file = $5
P
timeout 1500 /home/user/rotating_bs_solver/rotating_bs_solver rotating_bs.par > rotating_bs.log 2>&1 && touch done
tail -n 1 families2d.dat | cut -c1-200

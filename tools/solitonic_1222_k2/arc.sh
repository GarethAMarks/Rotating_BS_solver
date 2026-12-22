#!/bin/bash
# arc.sh M NR NTH CUR PREV STEPS : arclength continuation from two stars, saving every profile
M=$1; NR=$2; NTH=$3; CUR=$4; PREV=$5; ST=$6
d=/home/user/sol/arc/m$M; mkdir -p $d; cd $d
cat > p.par <<P
sequence_mode = rotating
continuation_mode = arclength
potential = solitonic
matter = scalar
sigma = 0.05
m_azimuthal = $M
Nr = $NR
Ntheta = $NTH
radial_grid = adaptive
radial_scale = 5
radial_scale_min_mass = 0.03
radial_log_fraction = 0.45
radial_cluster_fraction = 0.15
kappa_target = 25.132741228718345
delta_omega = 0.01
arclength_max_steps = $ST
first_law_tol = 0.05
wall_resolution_tol = 0.5
max_newton_iters = 60
light_rings = 1
ergoregion = 1
rot_max_steps = 400
delta_kappa = 1.0
omega_target = 0.15
init_file = $CUR
init_file_prev = $PREV
write_bsdata_per_step = 1
P
mkdir -p profiles; BS_PROFILE_EACH=1 timeout 14400 /tmp/solbuild/rotating_bs_solver p.par > log 2>&1

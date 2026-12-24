#!/bin/bash
# mka.sh m src Nr Nth omega0 domega ds_max wmin wmax nmax tag : arclength, every star kept
m=$1; o=/home/user/w/seg/${11}; mkdir -p $o/profiles; cd $o
cat > p.par <<EOP
sequence_mode = rotating
continuation_mode = arclength
potential = mini
matter = scalar
m_azimuthal = $m
Nr = $3
Ntheta = $4
radial_grid = adaptive
radial_scale = 5
radial_scale_min_mass = 0.03
radial_log_fraction = 0.6
radial_cluster_fraction = 0
kappa_target = 25.132741228718345
kappa = 25.132741228718345
init_file = $2
omega_target = $5
delta_omega = $6
arclength_ds_max = $7
arclength_omega_min = $8
arclength_omega_max = $9
arclength_max_steps = ${10}
first_law_tol = 0.02
wall_resolution_tol = 0.5
max_newton_iters = 30
light_rings = 1
ergoregion = 1
EOP
s=$(date +%s); OMP_NUM_THREADS=1 BS_PROFILE_EACH=1 /home/user/rotating_bs_solver/rotating_bs_solver p.par > log 2>&1
echo "${11} n=$(ls profiles|wc -l) $(( $(date +%s)-s ))s $(tail -1 log|cut -c1-150)"

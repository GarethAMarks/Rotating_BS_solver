#!/bin/bash
# mk.sh m src_profile Nr Nth start stop step tag  : omega march, every star kept
m=$1; src=$2; Nr=$3; Nth=$4; a=$5; b=$6; st=$7; o=/home/user/w/seg/$8; mkdir -p $o/profiles; cd $o
cat > p.par <<EOP
sequence_mode = rotating
continuation_mode = omega
potential = mini
matter = scalar
m_azimuthal = $m
Nr = $Nr
Ntheta = $Nth
radial_grid = adaptive
radial_scale = 5
radial_scale_min_mass = 0.03
radial_log_fraction = 0.6
radial_cluster_fraction = 0
kappa_target = 25.132741228718345
kappa = 25.132741228718345
init_file = $src
omega_target = $a
delta_omega = $st
rot_omega_stop = $b
first_law_tol = 0.02
wall_resolution_tol = 0.5
max_newton_iters = 30
light_rings = 1
ergoregion = 1
EOP
s=$(date +%s); OMP_NUM_THREADS=1 BS_PROFILE_EACH=1 /home/user/rotating_bs_solver/rotating_bs_solver p.par > log 2>&1
echo "$8 n=$(ls profiles|wc -l) $(( $(date +%s)-s ))s $(tail -1 log|cut -c1-150)"

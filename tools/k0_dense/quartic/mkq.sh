#!/bin/bash
# mkq.sh m tag init Nr Nth omega0 domega ds_max nmax omin omax mode[arclength|omega] [ostop] : quartic lambda=100, every star kept
o=/home/user/w/seg/$2; mkdir -p $o/profiles; cd $o
cat > p.par <<EOP
sequence_mode = rotating
continuation_mode = ${12}
potential = repulsive
matter = scalar
m_azimuthal = $1
Nr = $4
Ntheta = $5
radial_grid = adaptive
radial_scale = 5
radial_scale_min_mass = 0.03
radial_log_fraction = 0.6
radial_cluster_fraction = 0
kappa_target = 25.132741228718345
kappa = 25.132741228718345
init_file = $3
omega_target = $6
delta_omega = $7
arclength_ds_max = $8
arclength_max_steps = $9
arclength_omega_min = ${10}
arclength_omega_max = ${11}
rot_omega_stop = ${13:-.9}
first_law_tol = 0.02
wall_resolution_tol = 0.5
max_newton_iters = 30
light_rings = 1
ergoregion = 1
lambda_rep = 100
EOP
s=$(date +%s); OMP_NUM_THREADS=1 BS_PROFILE_EACH=1 /home/user/w/solver p.par > log 2>&1
echo "$2 n=$(ls profiles|wc -l) $(( $(date +%s)-s ))s $(tail -1 log|cut -c1-150)" >> /home/user/w/bg.log

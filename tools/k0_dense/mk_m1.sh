#!/bin/bash
# mkf.sh pot tag Nr Nth omega0 domega ds_max nmax init|none width [extra par lines]: arclength family m=1, every star kept
o=/home/user/w/seg/$2; mkdir -p $o/profiles; cd $o
{ cat <<EOP
sequence_mode = rotating
continuation_mode = arclength
potential = $1
matter = scalar
m_azimuthal = 1
Nr = $3
Ntheta = $4
radial_grid = adaptive
radial_scale = 5
radial_scale_min_mass = 0.03
radial_log_fraction = 0.6
radial_cluster_fraction = 0
kappa_target = 25.132741228718345
omega_target = $5
delta_omega = $6
arclength_ds_max = $7
arclength_max_steps = $8
arclength_omega_max = 0.9978
first_law_tol = 0.02
wall_resolution_tol = 0.5
max_newton_iters = 30
light_rings = 1
ergoregion = 1
lambda_rep = 100
sigma = 0.05
delta_kappa = 1.0
rot_seed_amp = 0.02
rot_seed_width = ${10}
EOP
[ "$9" != none ] && echo "init_file = $9
kappa = 25.132741228718345"; } > p.par
OMP_NUM_THREADS=1 BS_PROFILE_EACH=1 /home/user/rotating_bs_solver/rotating_bs_solver p.par > log 2>&1
echo "$2 n=$(ls profiles|wc -l) $(tail -1 log|cut -c1-150)"

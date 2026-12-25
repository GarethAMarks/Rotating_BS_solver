#!/bin/bash
# mk.sh tag matter m Nr Nth omega0 domega ds_max nmax omega_max seed|init=FILE [extra lines file]
o=/home/user/w/seg/$1; mkdir -p $o/profiles; cd $o
{ cat <<EOP
sequence_mode = rotating
continuation_mode = arclength
matter = $2
m_azimuthal = $3
Nr = $4
Ntheta = $5
radial_grid = adaptive
radial_scale = 5
radial_scale_min_mass = 0.03
radial_log_fraction = 0.6
radial_cluster_fraction = 0
corotating_radius = 0.2
omega_target = $6
delta_omega = $7
arclength_ds_max = $8
arclength_max_steps = $9
arclength_omega_max = ${10}
first_law_tol = 0.02
wall_resolution_tol = 0.5
max_newton_iters = 30
light_rings = 1
ergoregion = 1
EOP
[ $2 = dirac ] && echo "dirac_parity = -1
linear_preconditioner = lu"
case ${11} in init=*) echo "init_file = ${11#init=}";; *) echo "seed_file = /home/user/rotating_bs_solver/examples/seeds/${11}";; esac; } > p.par
s=$(date +%s); OMP_NUM_THREADS=1 BS_PROFILE_EACH=1 /home/user/w/src/rotating_bs_solver p.par > log 2>&1
echo "$1 n=$(ls profiles|wc -l) $(( $(date +%s)-s ))s $(tail -1 log|cut -c1-150)" >> /home/user/w/bg.log

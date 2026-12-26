#!/bin/bash
# mkd.sh tag 2m init w0 w1 step Nth : Dirac omega march towards omega = 1, every star kept
o=/home/user/w/seg/$1; mkdir -p $o/profiles; cd $o
cat > p.par <<EOP
sequence_mode = rotating
continuation_mode = omega
matter = dirac
m_azimuthal = $2
dirac_parity = -1
Nr = 200
Ntheta = $7
radial_grid = adaptive
radial_scale = 6
radial_scale_min_mass = 0.03
linear_preconditioner = lu
max_newton_iters = 40
init_file = $3
omega_target = $4
rot_omega_stop = $5
delta_omega = $6
light_rings = 0
ergoregion = 0
first_law_tol = 0.03
EOP
s=$(date +%s); OMP_NUM_THREADS=1 BS_PROFILE_EACH=1 ../../src/rotating_bs_solver p.par > log 2>&1
echo "$1 n=$(ls profiles|wc -l) $(( $(date +%s)-s ))s $(tail -1 log|cut -c1-150)" >> /home/user/w/bg.log

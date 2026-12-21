#!/bin/bash
# serial: bump m_az -> m_az+2 at omega .75, then omega chain down for each family
prev=/home/user/work/dirac/runs/d5_w0.75/bs2d.dat
for M in 7 9 11; do
  NTH=51; [ $M -ge 11 ] && NTH=61
  d=/home/user/work/dirac/runs/d${M}_w0.75; mkdir -p $d; cd $d
  if ! [ -f bs2d.dat ]; then
  /tmp/pv/bin/python /mnt/project-files/boson_star_high_m/data/proca_dirac/bump_m.py $prev init.dat $M 1.2
  cat > rotating_bs.par <<P
sequence_mode = rotating
continuation_mode = omega
matter = dirac
m_azimuthal = $M
dirac_parity = -1
Nr = 300
Ntheta = $NTH
radial_grid = adaptive
radial_scale = 5
linear_preconditioner = lu
max_newton_iters = 40
delta_omega = 0.01
first_law_tol = 0.03
wall_resolution_tol = 0.5
light_rings = 1
ergoregion = 1
omega_target = 0.75
init_file = init.dat
rot_omega_stop = 0.75
P
  OMP_NUM_THREADS=2 /home/user/rotating_bs_solver/rotating_bs_solver rotating_bs.par > log.txt 2>&1
  fi
  grep "initial star" log.txt; [ -f bs2d.dat ] || { echo "m$M FAIL"; exit 1; }
  prev=$d/bs2d.dat
done
echo bumps done

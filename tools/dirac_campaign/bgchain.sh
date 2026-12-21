#!/bin/bash
# usage: bgchain.sh TAG M_AZ INIT_BS2D NR NTH "w1 w2 ..."   (omega continuation, downward)
TAG=$1; MAZ=$2; INIT=$3; NR=$4; NTH=$5; WS=$6
BASE=/home/user/work/dirac/bg/$TAG
mkdir -p $BASE
prev=$INIT
okw() { head -1 $1 | python3 -c "import sys,re; w=float(re.search(r' omega=([0-9.eE+-]+)',sys.stdin.read()).group(1)); sys.exit(0 if abs(w-$2)<1e-6 else 1)"; }
for w in $WS; do
  d=$BASE/w$w
  if [ -f $d/bs2d.dat ] && okw $d/bs2d.dat $w; then prev=$d/bs2d.dat; continue; fi
  mkdir -p $d; cd $d
  cat > rotating_bs.par <<P
sequence_mode = rotating
continuation_mode = omega
matter = dirac
m_azimuthal = $MAZ
dirac_parity = -1
Nr = $NR
Ntheta = $NTH
radial_grid = adaptive
radial_scale = 5
linear_preconditioner = lu
max_newton_iters = 30
delta_omega = 0.01
arclength_max_steps = 400
first_law_tol = 0.03
wall_resolution_tol = 0.5
light_rings = 1
ergoregion = 1
init_file = $prev
rot_omega_stop = $w
P
  OMP_NUM_THREADS=${OMP:-2} /home/user/rotating_bs_solver/rotating_bs_solver rotating_bs.par > log.txt 2>&1
  if okw bs2d.dat $w; then prev=$d/bs2d.dat; echo "$TAG $w ok"; else echo "$TAG $w FAIL"; break; fi
done

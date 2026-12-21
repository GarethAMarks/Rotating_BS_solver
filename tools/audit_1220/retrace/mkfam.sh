#!/bin/bash
# mkfam.sh m Nr Nth stop widths...
m=$1; Nr=$2; Nth=$3; stop=$4; shift 4; d=/home/user/spot/fam$m; mkdir -p $d/snaps; cd $d
for wid in "$@"; do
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
omega_target = 0.95
rot_seed_amp = 0.01
rot_seed_width = $wid
delta_omega = 0.005
rot_omega_stop = $stop
first_law_tol = 0.02
wall_resolution_tol = 0.5
max_newton_iters = 30
light_rings = 1
ergoregion = 1
EOP
  rm -f bs2d.dat; last=""
  OMP_NUM_THREADS=1 /home/user/rotating_bs_solver/rotating_bs_solver p.par > solver.log 2>&1 &
  pid=$!
  while kill -0 $pid 2>/dev/null; do
    if [ -s bs2d.dat ]; then s=$(stat -c %Y bs2d.dat); if [ "$s" != "$last" ]; then sleep 1; w=$(head -1 bs2d.dat | grep -o "omega=[0-9.]*" | cut -d= -f2); cp bs2d.dat snaps/w$w.dat; last=$s; fi; fi; sleep 1
  done
  w=$(head -1 bs2d.dat | grep -o "omega=[0-9.]*" | cut -d= -f2); cp bs2d.dat snaps/w$w.dat
  grep -q "ok\] Rotating" solver.log && { echo "m$m width $wid ok"; break; } || echo "m$m width $wid fail"
done

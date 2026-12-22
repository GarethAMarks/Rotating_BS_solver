#!/bin/bash
# re-solve second-arm spiral backgrounds at 400x61 (fixed omega, init from the 300x41 profile) to test background resolution
cd /home/user/work/m1hr/bgres
for p in "$@"; do
  d=f$(printf %05d $p); mkdir -p $d/out; f=/home/user/work/m1hr/down/profiles/bs2d_$(printf %05d $p).dat
  w=$(head -1 $f | sed 's/.*omega=\([0-9.eE+-]*\).*/\1/')
  sed -e "s|^omega_target.*|omega_target = $w|" -e "s|^rot_omega_stop.*|rot_omega_stop = $w|" -e "s|^init_file.*|init_file = $f|" d00060/rotating_bs.par > $d/rotating_bs.par
  (cd $d && OMP_NUM_THREADS=2 /home/user/rotating_bs_solver/rotating_bs_solver rotating_bs.par > solver.log 2>&1)
  echo "$p $w $(tail -n 1 $d/families2d.dat | awk '{print $2, $3, $5}')" >> far.log
done

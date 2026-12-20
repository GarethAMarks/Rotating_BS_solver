#!/bin/bash
# chain2.sh name base.par "w1 w2 ..." [extra key=val lines]  -> bg_<name>/w<w>.dat (omega march from w1 seed)
name=$1; base=$2; ws=$3; extra=$4; S=/home/user/rotating_bs_solver/rotating_bs_solver
d=/home/user/work/dip/bg_$name; mkdir -p $d/run; cd $d/run
prev=""; pw=""
for w in $ws; do
  [ -z "$pw" ] && pw=$w
  [ -f $d/w$w.dat ] && { prev=$d/w$w.dat; pw=$w; continue; }
  grep -v -E '^\s*(continuation_mode|omega_target|delta_omega|rot_omega_stop|rot_max_steps|init_file|arclength)' $base > p.par
  printf "continuation_mode = omega\nomega_target = $pw\ndelta_omega = 0.005\nrot_omega_stop = $w\nrot_max_steps = 400\n$extra\n" >> p.par
  [ -n "$prev" ] && echo "init_file = $prev" >> p.par
  rm -f bs2d.dat
  OMP_NUM_THREADS=1 $S p.par > log_w$w.txt 2>&1
  hw=$(head -1 bs2d.dat | sed 's/.*omega=\([0-9.e+-]*\).*/\1/')
  ok=$(grep -c 'Rotating solve completed' log_w$w.txt)
  echo "w=$w header omega=$hw ok=$ok"
  python3 -c "import sys; sys.exit(0 if abs($hw-$w)<1e-9 and $ok>0 else 1)" || { echo FAIL $w; exit 1; }
  cp bs2d.dat $d/w$w.dat; prev=$d/w$w.dat; pw=$w
done

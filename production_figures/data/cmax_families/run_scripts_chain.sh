#!/bin/bash
# chain solitonic seed pairs: mini -> sigma 0.4 -> 0.25 -> 0.16 -> 0.12 -> 0.1 -> 0.08 (2 arclength steps each)
src=$1   # seeds/seed_m{m}_N{N}_T{T}
prev=$src
flip=1
for s in 0.4 0.28 0.2 0.16 0.14 0.12 0.11 0.1 0.09 0.08; do
  d=${src}_sig$s; mkdir -p $d
  [ -f $d/bs2d_prev.dat ] && { prev=$d; continue; }
  if [ $flip = 1 ]; then A=bs2d_prev.dat; B=bs2d.dat; else A=bs2d.dat; B=bs2d_prev.dat; fi; flip=$((1-flip))
  sed -e 's/^potential = .*/potential = solitonic/' -e '/^lambda_rep/d' -e '/^rot_seed/d' -e '/^omega_target/d' $src/run.par > $d/run.par
  printf "sigma = $s\nomega_target = 0.95\ninit_file = $(pwd)/$prev/$A\ninit_file_prev = $(pwd)/$prev/$B\nmax_newton_iters = 60\n" >> $d/run.par
  sed -i 's/^max_newton_iters = 30$//' $d/run.par
  (cd $d && OMP_NUM_THREADS=1 /home/user/rotating_bs_solver/rotating_bs_solver run.par > log 2>&1)
  [ -f $d/bs2d_prev.dat ] || { echo "FAIL $d"; exit 1; }
  echo "ok $d $(tail -1 $d/families2d.dat | awk '{print $2,$3}')"; prev=$d
done

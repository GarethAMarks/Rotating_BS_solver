#!/bin/bash
# worker.sh W NW : processes profiles i with i % NW == W (up leg first, then down), loops until the solver finished and all are done
W=$1; NW=$2; cd /home/user/work/m1hr
export OMP_NUM_THREADS=1 TGTS="0.02,0.015j" NEV=8
while true; do
  i=0; left=0
  for p in $(ls -d $PWD/up/profiles/*.dat $PWD/down/profiles/*.dat 2>/dev/null); do
    if [ $((i % NW)) -eq $W ]; then
      leg=$(basename $(dirname $(dirname $p))); idx=$(basename $p .dat | sed 's/bs2d_//')
      if ! grep -q DONE modes/${leg}_${idx}_Ns160.txt 2>/dev/null; then /tmp/pv/bin/python -I m1_modes.py $p >> modes/worker$W.log 2>&1; left=1; fi
    fi
    i=$((i+1))
  done
  if [ $left -eq 0 ] && ! pgrep -f "rotating_bs_solver rotating_bs.par" >/dev/null; then break; fi
  sleep 30
done
echo finished >> modes/worker$W.log

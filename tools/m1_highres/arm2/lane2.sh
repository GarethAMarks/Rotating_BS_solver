#!/bin/bash
# lane2.sh NS p1 p2 ... : modes (R25 b7) on the 400x61 re-solved second-arm backgrounds, waiting for each background
cd /home/user/work/m1far; N=$1; shift
export TGTS=0.015j,0.035j,0.055j,0.075j,0.1j
for p in "$@"; do P=$(printf %05d $p); B=/home/user/work/m1hr/bgres/f$P/bs2d.dat
  while ! grep -q "^$p " /home/user/work/m1hr/bgres/far.log; do sleep 30; done
  ./probe2.sh $B hr$P 25 7 $N; echo "$p $N lane2 done" >> lane2.log
done

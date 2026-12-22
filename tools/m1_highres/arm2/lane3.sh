#!/bin/bash
# lane3.sh R b NS p1 p2 ... : second grid on the 400x61 backgrounds
cd /home/user/work/m1far; R=$1; Bb=$2; N=$3; shift 3
export TGTS=0.015j,0.035j,0.055j,0.075j,0.1j
for p in "$@"; do P=$(printf %05d $p); ./probe2.sh /home/user/work/m1hr/bgres/f$P/bs2d.dat hr$P $R $Bb $N; echo "$p R$R b$Bb $N lane3 done" >> lane3.log; done

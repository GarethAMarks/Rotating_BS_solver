#!/bin/bash
# pass C: compact part (down idx 25-75) with Ns 160/200, Nth 12, R 60, b 3, gauge source .05 + damping .5
W=$1; NW=$2; cd /home/user/work/m1hr
export OMP_NUM_THREADS=1 TGTS="0.02,0.03j,0.07j" NEV=6 TAG=_c NSLIST=160,200 NTH=12 RMAX=60 BSTR=3 GSRC=0.05 DAMP=0.5
i=0
for n in $(seq 25 75); do
  p=$PWD/down/profiles/$(printf "bs2d_%05d.dat" $n)
  if [ $((i % NW)) -eq $W ]; then /tmp/pv/bin/python -I m1_modes.py $p >> modes/workerC$W.log 2>&1; fi
  i=$((i+1))
done
echo finished >> modes/workerC$W.log

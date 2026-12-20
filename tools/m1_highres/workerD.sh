#!/bin/bash
# pass D: compact part (down idx 40-75) with Ns 160/200, Nth 12, R 100, b 4, gauge source .05 + damping .5
# (pass C used R 60 b 3: gauge source + small box biased chi by 7e-4 rel at w .80; R 100 b 4 bias 3.5e-5 there, none at w .657)
W=$1; NW=$2; cd /home/user/work/m1hr
export OMP_NUM_THREADS=2 TGTS="0.02,0.04j,0.08j" NEV=6 TAG=_d NSLIST=160,200 NTH=12 RMAX=100 BSTR=4 GSRC=0.05 DAMP=0.5
i=0
for n in $(seq 40 75); do
  p=$PWD/down/profiles/$(printf "bs2d_%05d.dat" $n)
  if [ $((i % NW)) -eq $W ]; then /tmp/pv/bin/python -I m1_modes.py $p >> modes/workerD$W.log 2>&1; fi
  i=$((i+1))
done
echo finished >> modes/workerD$W.log

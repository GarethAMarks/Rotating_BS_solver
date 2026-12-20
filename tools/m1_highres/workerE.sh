#!/bin/bash
# pass D extension: down idx 25-39 (M_max region + overlap with main pass), same settings as pass D
# (pass C used R 60 b 3: gauge source + small box biased chi by 7e-4 rel at w .80; R 100 b 4 bias 3.5e-5 there, none at w .657)
W=$1; NW=$2; cd /home/user/work/m1hr
export OMP_NUM_THREADS=1 TGTS="0.02,0.006,0.01j,0.04j" NEV=6 TAG=_d NSLIST=160,200 NTH=12 RMAX=100 BSTR=4 GSRC=0.05 DAMP=0.5
i=0
for n in $(seq 25 39); do
  p=$PWD/down/profiles/$(printf "bs2d_%05d.dat" $n)
  if [ $((i % NW)) -eq $W ]; then /tmp/pv/bin/python -I m1_modes.py $p >> modes/workerE$W.log 2>&1; fi
  i=$((i+1))
done
echo finished >> modes/workerE$W.log

#!/bin/bash
# pass H: dense omega-march stars around M_max (dense/profiles 901-924), compact settings as pass D
W=$1; NW=$2; cd /home/user/work/m1hr
export OMP_NUM_THREADS=2 TGTS="0.008,0.008j" NEV=8 TAG=_d NSLIST=160,200 NTH=12 RMAX=100 BSTR=4 GSRC=0.05 DAMP=0.5
i=0
for n in $(seq 901 924); do
  p=$PWD/dense/profiles/$(printf "bs2d_%05d.dat" $n)
  if [ $((i % NW)) -eq $W ]; then /tmp/pv/bin/python -I m1_modes.py $p >> modes/workerH$W.log 2>&1; fi
  i=$((i+1))
done
echo finished >> modes/workerH$W.log

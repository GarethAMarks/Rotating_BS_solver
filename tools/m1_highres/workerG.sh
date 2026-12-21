#!/bin/bash
# pass G: spiral past omega_min (down idx 70 overlap, then every 2nd star 76-164): Ns 160/200, Nth 12, R 60, b 5, gsrc .05, damp .5
# (b=4 R100 loses the mode on the spiral: gauge violation 1e-3 by idx 76; b=5 R60 gives gv 2e-6 at idx 80)
W=$1; NW=$2; cd /home/user/work/m1hr
export OMP_NUM_THREADS=2 TGTS="0.12j,0.03j,0.01" NEV=6 TAG=_g NSLIST=160,200 NTH=12 RMAX=60 BSTR=5 GSRC=0.05 DAMP=0.5
i=0
for n in 70 $(seq 76 2 164); do
  p=$PWD/down/profiles/$(printf "bs2d_%05d.dat" $n)
  if [ $((i % NW)) -eq $W ]; then /tmp/pv/bin/python -I m1_modes.py $p >> modes/workerG$W.log 2>&1; fi
  i=$((i+1))
done
echo finished >> modes/workerG$W.log

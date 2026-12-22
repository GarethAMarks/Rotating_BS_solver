#!/bin/bash
# pass J ('s6'): fundamental on the late spiral toward M_min, no gauge source / no damping, R40 b6 (probe: the 'second growing mode' is a gauge-source artefact)
W=$1; NW=$2; cd /home/user/work/m1hr
export OMP_NUM_THREADS=3 TGTS="0.10j,0.125j" NEV=8 TAG=_p6u NSLIST=160,200 NTH=12 RMAX=40 BSTR=6 GSRC=0 DAMP=0
i=0
for n in $(seq 89 2 127); do
  p=$PWD/down/profiles/$(printf "bs2d_%05d.dat" $n)
  if [ $((i % NW)) -eq $W ]; then /tmp/pv/bin/python -I m1_modes.py $p >> modes/workerJ$W.log 2>&1; fi
  i=$((i+1))
done
echo finished >> modes/workerJ$W.log

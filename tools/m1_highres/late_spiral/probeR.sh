#!/bin/bash
# probe: smaller box R25 (finer central spacing) for the late-spiral fundamental and overtone
cd /home/user/work/m1hr
export OMP_NUM_THREADS=3 TGTS="0.10j,0.125j" NEV=8 TAG=_p6r25 NSLIST=160,200 NTH=12 RMAX=25 BSTR=6 GSRC=0 DAMP=0
for n in 117 121; do /tmp/pv/bin/python -I m1_modes.py $PWD/down/profiles/$(printf "bs2d_%05d.dat" $n) >> modes/probeR.log 2>&1; done
cd /home/user/work/m1ot
export NTH=12 R=25 B=6 GSRC=0 DAMP=0 NEV=10 OMP_NUM_THREADS=3 TGTS=0.004,0.015,0.004j,0.015j
for n in 121 122; do for N in 160 200; do NS=$N /tmp/pv/bin/python -I mode_struct.py /home/user/work/m1hr/down/profiles/bs2d_00$n.dat zr25_00${n}_Ns$N.npz > zr25_00${n}_Ns$N.log 2>&1; done; done
echo finished >> /home/user/work/m1hr/modes/probeR.log

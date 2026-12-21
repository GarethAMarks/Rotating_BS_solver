#!/bin/bash
cd /home/user/work/m1hr
export OMP_NUM_THREADS=1 NEV=6
for i in 00020 00036; do TGTS="0.02,0.01j" NSLIST=120,160 /tmp/pv/bin/python -I m1_modes.py $PWD/hr/profiles/bs2d_$i.dat >> tests/hr.log 2>&1; done
TGTS="0.08j" NSLIST=160,200 TAG=_d NTH=12 RMAX=100 BSTR=4 GSRC=0.05 DAMP=0.5 /tmp/pv/bin/python -I m1_modes.py $PWD/hr/profiles/bs2d_00060.dat >> tests/hr.log 2>&1
echo finished >> tests/hr.log

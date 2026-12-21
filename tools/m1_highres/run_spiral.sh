#!/bin/bash
cd /home/user/work/m1hr
export OMP_NUM_THREADS=1 NEV=6 TGTS="0.1j,0.05j,0.02j,0.01" NSLIST=160 TAG=_s NTH=12 RMAX=100 BSTR=4 GSRC=0.05 DAMP=0.5
for i in 00100 00140; do /tmp/pv/bin/python -I m1_modes.py $PWD/down/profiles/bs2d_$i.dat >> tests/spiral.log 2>&1; done
echo finished >> tests/spiral.log

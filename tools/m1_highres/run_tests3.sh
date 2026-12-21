#!/bin/bash
cd /home/user/work/m1hr
export OMP_NUM_THREADS=1 NEV=6
P=$PWD/down/profiles/bs2d_00060.dat
TGTS="0.08j,0.03j" NSLIST=160 TAG=_t9 NTH=12 RMAX=150 BSTR=4 GSRC=0.05 DAMP=0.5 /tmp/pv/bin/python -I m1_modes.py $P >> tests/tests.log 2>&1
P=$PWD/down/profiles/bs2d_00030.dat
TGTS="0.02" NSLIST=120 TAG=_t10 NTH=10 RMAX=100 BSTR=4 GSRC=0.05 DAMP=0.5 /tmp/pv/bin/python -I m1_modes.py $P >> tests/tests.log 2>&1
echo finished3 >> tests/tests.log

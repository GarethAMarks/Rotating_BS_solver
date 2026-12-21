#!/bin/bash
cd /home/user/work/m1hr
export OMP_NUM_THREADS=1 TGTS="0.0008,0.0015" NEV=8 NSLIST=120,160 TAG=_n NTH=10 RMAX=1000 BSTR=4
for i in 00034 00035; do /tmp/pv/bin/python -I m1_modes.py $PWD/up/profiles/bs2d_$i.dat >> tests/newt.log 2>&1; done
echo finished >> tests/newt.log

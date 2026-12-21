#!/bin/bash
cd /home/user/work/m1hr
export OMP_NUM_THREADS=4 NEV=6 NTH=12 RMAX=60 GSRC=0.05 DAMP=0.5
for i in 00088 00090 00086; do TAG=_g BSTR=5 NSLIST=240 TGTS="0.115j,0.105j" /tmp/pv/bin/python -I m1_modes.py $PWD/down/profiles/bs2d_$i.dat >> tests/spiral3.log 2>&1; done
for i in 00120 00150; do TAG=_h BSTR=6 NSLIST=200 TGTS="0.12j,0.03j,0.01" /tmp/pv/bin/python -I m1_modes.py $PWD/down/profiles/bs2d_$i.dat >> tests/spiral3.log 2>&1; done
echo finished >> tests/spiral3.log

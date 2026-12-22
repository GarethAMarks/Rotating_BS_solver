#!/bin/bash
# overtone (l=1-content tracker) on the late spiral toward M_min, undamped, R40 b6
cd /home/user/work/m1ot
export RIN=12 FIMIN=0.2 FL=0 FMIN=0.5 TOL=0.15 NSLIST=160,200 NTH=12 R=40 B=6 GSRC=0 DAMP=0 NEV=10 OMP_NUM_THREADS=2
/tmp/pv/bin/python -I ot_track2.py V1 0.0047532,0.0033975 $(for i in $(seq 115 2 131); do printf "/home/user/work/m1hr/down/profiles/bs2d_%05d.dat " $i; done) >> laneV.log 2>&1
echo finished >> laneV.log

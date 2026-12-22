#!/bin/bash
# one-theta-node (l=3-content) mode from omega .674 along the spiral toward M_min, undamped, R40 b6
cd /home/user/work/m1ot
while ! grep -q finished runZ.log 2>/dev/null; do sleep 30; done
export RIN=12 FIMIN=0.2 FL=1 FMIN=0.3 TOL=0.08 NSLIST=160,200 NTH=12 R=40 B=6 GSRC=0 DAMP=0 NEV=10 OMP_NUM_THREADS=2
/tmp/pv/bin/python -I ot_track2.py W1 0.051585,0.055792 $(for i in $(seq 57 2 125); do printf "/home/user/work/m1hr/down/profiles/bs2d_%05d.dat " $i; done) >> laneW.log 2>&1
echo finished >> laneW.log

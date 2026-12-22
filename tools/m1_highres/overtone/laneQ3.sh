#!/bin/bash
# one-theta-node partner on the spiral (b6 R40), run in parallel to Q1; seed = ratio to the overtone at down 44 (1.137) x overtone at 71
cd /home/user/work/m1ot
export ANG=1 NAREQ=0 NEV=12 NT=3 NTH=12 GSRC=0.05 DAMP=0.5 OMP_NUM_THREADS=3 NSLIST=160,200 R=40 B=6
/tmp/pv/bin/python -I ot_track.py Q3 0.2176 $(for i in $(seq 71 2 103); do printf "/home/user/work/m1hr/down/profiles/bs2d_%05d.dat " $i; done) >> laneQ3.log 2>&1
echo finished >> laneQ3.log

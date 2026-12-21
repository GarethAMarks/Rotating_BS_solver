#!/bin/bash
# late spiral with harder clustering (b6, R40; Ns200 vs 240 agree to 6e-7 at profile 93): continue toward the mass minimum
cd /home/user/work/m1ot
export OMP_NUM_THREADS=3 NSLIST=160,200 NTH=12 R=40 B=6 GSRC=0.05 DAMP=0.5 NEV=10 NT=1 NAREQ=1
/tmp/pv/bin/python -I ot_track.py S8 0.14071725 $(for i in $(seq 95 2 141); do printf "/home/user/work/m1hr/down/profiles/bs2d_%05d.dat " $i; done) >> laneS8.log 2>&1
echo finished >> laneS8.log

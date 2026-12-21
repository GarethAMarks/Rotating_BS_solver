#!/bin/bash
# wide eigenvalue lists on the late spiral (b6 R40) for manual tracking toward the mass minimum
cd /home/user/work/m1ot
export OMP_NUM_THREADS=3 NSLIST=160,200 NTH=12 R=40 B=6 GSRC=0.05 DAMP=0.5 NEV=12 NT=3 NAREQ=0
for a in "105 0.0974" "107 0.0886" "111 0.0677" "113 0.055" "115 0.036" "117 0.02"; do set -- $a
/tmp/pv/bin/python -I ot_track.py S9 $2 /home/user/work/m1hr/down/profiles/bs2d_00$1.dat >> laneS9.log 2>&1; done
echo finished >> laneS9.log

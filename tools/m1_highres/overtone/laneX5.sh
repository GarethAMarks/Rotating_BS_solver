#!/bin/bash
# b6 R40 rechecks of b5 spiral stars (S6/S6b)
cd /home/user/work/m1ot
export OMP_NUM_THREADS=3 NSLIST=160,200 NTH=12 R=40 B=6 GSRC=0.05 DAMP=0.5 NEV=10 NT=1 NAREQ=1
for i in 71 79 87 91; do p=$(grep -h "down 000$i " laneS6.log laneS6b.log | awk '{print $NF}')
/tmp/pv/bin/python -I ot_track.py X5 $p /home/user/work/m1hr/down/profiles/bs2d_000$i.dat >> laneX5.log 2>&1; done
echo finished >> laneX5.log

#!/bin/bash
# spiral continuation toward the mass minimum (profile ~123), g settings
cd /home/user/work/m1ot
until grep -q DONE out/down_00020_Ns200_otX1.txt 2>/dev/null && grep -q DONE out/down_00069_Ns200_otX2.txt 2>/dev/null; do sleep 20; done
export OMP_NUM_THREADS=3 NSLIST=160,200 NTH=12 R=60 B=5 GSRC=0.05 DAMP=0.5 NEV=8 NT=1
/tmp/pv/bin/python -I ot_track.py S6b 0.1577293 $(for i in $(seq 89 2 141); do printf "/home/user/work/m1hr/down/profiles/bs2d_%05d.dat " $i; done) >> laneS6b.log 2>&1
echo finished >> laneS6b.log

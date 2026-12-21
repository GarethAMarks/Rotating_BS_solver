#!/bin/bash
cd /home/user/work/m1ot; export OMP_NUM_THREADS=1 NSLIST=120,160 NTH=10 B=4 NEV=6
/tmp/pv/bin/python -I ot_track.py S2 0.012076 $(for i in $(seq 19 -1 1); do printf "/home/user/work/m1hr/up/profiles/bs2d_%05d.dat " $i; done) $(for i in $(seq 1 24); do printf "/home/user/work/m1hr/down/profiles/bs2d_%05d.dat " $i; done) >> laneS2.log 2>&1
echo finished >> laneS2.log

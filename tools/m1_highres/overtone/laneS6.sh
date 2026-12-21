#!/bin/bash
cd /home/user/work/m1ot; export OMP_NUM_THREADS=2 NSLIST=160,200 NTH=12 R=60 B=5 GSRC=0.05 DAMP=0.5 NEV=8 NT=1
/tmp/pv/bin/python -I ot_track.py S6 0.19362399 $(for i in $(seq 71 2 87); do printf "/home/user/work/m1hr/down/profiles/bs2d_%05d.dat " $i; done) >> laneS6.log 2>&1
echo finished >> laneS6.log

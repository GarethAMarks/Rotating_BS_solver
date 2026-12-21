#!/bin/bash
cd /home/user/work/m1ot; export OMP_NUM_THREADS=2 NSLIST=160,200 NTH=12 R=100 B=4 GSRC=0.05 DAMP=0.5 NEV=8 NT=1
/tmp/pv/bin/python -I ot_track.py S5 0.16846 $(for i in $(seq 49 2 69); do printf "/home/user/work/m1hr/down/profiles/bs2d_%05d.dat " $i; done) >> laneS5.log 2>&1
echo finished >> laneS5.log

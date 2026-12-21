#!/bin/bash
cd /home/user/work/m1ot; export OMP_NUM_THREADS=1 NSLIST=120,160 NTH=10 B=4 NEV=6
/tmp/pv/bin/python -I ot_track.py S1 0.012076 $(for i in $(seq 20 33); do printf "/home/user/work/m1hr/up/profiles/bs2d_%05d.dat " $i; done) >> laneS1.log 2>&1
R=1000 /tmp/pv/bin/python -I ot_track.py S1b $(tail -1 laneS1.log | grep -o 'pick [0-9.]*' | cut -d' ' -f2) /home/user/work/m1hr/up/profiles/bs2d_00034.dat /home/user/work/m1hr/up/profiles/bs2d_00035.dat >> laneS1.log 2>&1
echo finished >> laneS1.log

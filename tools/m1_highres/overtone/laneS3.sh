#!/bin/bash
cd /home/user/work/m1ot; export OMP_NUM_THREADS=4 NSLIST=120,160 NTH=10 B=4 NEV=6
/tmp/pv/bin/python -I ot_track.py S3 0.034 $(for i in $(seq 1 24); do printf "/home/user/work/m1hr/down/profiles/bs2d_%05d.dat " $i; done) >> laneS3.log 2>&1
echo finished >> laneS3.log

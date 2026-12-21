#!/bin/bash
# overtone on the dense omega-march stars around M_max (compact settings as S4)
cd /home/user/work/m1ot
export OMP_NUM_THREADS=2 NSLIST=160,200 NTH=12 R=100 B=4 GSRC=0.05 DAMP=0.5 NEV=8 NT=1 NAREQ=1
/tmp/pv/bin/python -I ot_track.py S10 0.126401 $(for i in $(seq 901 924); do printf "/home/user/work/m1hr/dense/profiles/bs2d_%05d.dat " $i; done) >> laneS10.log 2>&1
echo finished >> laneS10.log

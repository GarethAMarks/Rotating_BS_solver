#!/bin/bash
# one-theta-node mode, restart after the Q1 tracker ran onto another branch at 55 (seeds: the na1 nb1 mode at 53, 55)
cd /home/user/work/m1ot
export ANG=1 NAREQ=0 NEV=12 NT=3 TOL=0.04 NTH=12 GSRC=0.05 DAMP=0.5
(export OMP_NUM_THREADS=4 NSLIST=160,200 R=100 B=4
 /tmp/pv/bin/python -I ot_track.py Q1 0.22712376,0.23620342 $(for i in $(seq 57 2 69); do printf "/home/user/work/m1hr/down/profiles/bs2d_%05d.dat " $i; done) >> laneQb.log 2>&1)
echo finished >> laneQb.log

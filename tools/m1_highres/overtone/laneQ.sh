#!/bin/bash
# one-theta-node partner (quadrupole-like lowest mode) past the avoided crossing: down 29 -> spiral
cd /home/user/work/m1ot
export ANG=1 NAREQ=0 NEV=10 NT=1 NTH=12 GSRC=0.05 DAMP=0.5
(export OMP_NUM_THREADS=4 NSLIST=160,200 R=100 B=4
 /tmp/pv/bin/python -I ot_track.py Q1 0.11823802 $(for i in $(seq 29 47) $(seq 49 2 69); do printf "/home/user/work/m1hr/down/profiles/bs2d_%05d.dat " $i; done) >> laneQ.log 2>&1)
P=$(grep pick laneQ.log | grep -v None | tail -n1 | awk '{print $NF}')
(export OMP_NUM_THREADS=4 NSLIST=160,200 R=40 B=6
 /tmp/pv/bin/python -I ot_track.py Q2 $P $(for i in $(seq 71 2 103); do printf "/home/user/work/m1hr/down/profiles/bs2d_%05d.dat " $i; done) >> laneQ.log 2>&1)
echo finished >> laneQ.log

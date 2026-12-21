#!/bin/bash
# settings cross-checks: d settings at down 20 (vs main S3), g settings at down 69 (vs d S5), main settings at down 25 (vs d S4)
cd /home/user/work/m1ot
(export OMP_NUM_THREADS=2 NSLIST=160,200 NTH=12 R=100 B=4 GSRC=0.05 DAMP=0.5 NEV=8 NT=1
 /tmp/pv/bin/python -I ot_track.py X1 0.089115 /home/user/work/m1hr/down/profiles/bs2d_00020.dat > laneX1.log 2>&1) &
(export OMP_NUM_THREADS=2 NSLIST=160,200 NTH=12 R=60 B=5 GSRC=0.05 DAMP=0.5 NEV=8 NT=1
 /tmp/pv/bin/python -I ot_track.py X2 0.193628 /home/user/work/m1hr/down/profiles/bs2d_00069.dat > laneX2.log 2>&1) &
wait
(export OMP_NUM_THREADS=4 NSLIST=120,160 NTH=10 R=150 B=4 GSRC=0 DAMP=0 NEV=8 NT=1
 /tmp/pv/bin/python -I ot_track.py X3 0.104728 /home/user/work/m1hr/down/profiles/bs2d_00025.dat > laneX3.log 2>&1)
echo finished > laneX.done

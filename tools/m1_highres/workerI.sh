#!/bin/bash
# pass I: fix-ups on the dense stars. 922-924: compact settings with a target at the expected growth rate;
# 911 (chi ~ .003 next to the gauge-source constraint modes): no gauge source, no damping (pass 'u').
cd /home/user/work/m1hr
(export OMP_NUM_THREADS=2 TGTS="0.008j,0.019j" NEV=8 TAG=_d NSLIST=160,200 NTH=12 RMAX=100 BSTR=4 GSRC=0.05 DAMP=0.5
 for n in 922 923 924; do /tmp/pv/bin/python -I m1_modes.py $PWD/dense/profiles/bs2d_00$n.dat >> modes/workerI.log 2>&1; done) &
(export OMP_NUM_THREADS=2 TGTS="0.003,0.003j,0.006" NEV=8 TAG=_u NSLIST=160,200 NTH=12 RMAX=100 BSTR=4 GSRC=0 DAMP=0
 for n in 911 910 912; do /tmp/pv/bin/python -I m1_modes.py $PWD/dense/profiles/bs2d_00$n.dat >> modes/workerIu.log 2>&1; done) &
wait; echo finished >> modes/workerI.log

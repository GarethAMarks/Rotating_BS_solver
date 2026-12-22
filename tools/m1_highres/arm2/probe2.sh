#!/bin/bash
# probe2.sh BGFILE TAG R b Ns : fundamental + overtone map on an arbitrary background
cd /home/user/work/m1far
export NTH=12 R=$3 B=$4 GSRC=0 DAMP=0 NEV=10 OMP_NUM_THREADS=2 TGTS=${TGTS:-0.02j,0.045j,0.075j,0.1j} NS=$5
f=g_$2_R$3_b$4_Ns$5.npz
[ -f $f ] || /tmp/pv/bin/python -I /home/user/work/m1ot/mode_struct.py $1 $f > ${f%.npz}.log 2>&1
echo "$f done" >> probe.log

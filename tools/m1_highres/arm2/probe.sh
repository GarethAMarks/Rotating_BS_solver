#!/bin/bash
# grid probe past M_min: fundamental + overtone (both imaginary) at profile $1 with R=$2 b=$3 Ns=$4
cd /home/user/work/m1far
export NTH=12 R=$2 B=$3 GSRC=0 DAMP=0 NEV=10 OMP_NUM_THREADS=2 TGTS=0.02j,0.045j,0.075j,0.1j NS=$4
f=g_$(printf %05d $1)_R$2_b$3_Ns$4.npz
[ -f $f ] || /tmp/pv/bin/python -I /home/user/work/m1ot/mode_struct.py /home/user/work/m1hr/down/profiles/bs2d_$(printf %05d $1).dat $f > ${f%.npz}.log 2>&1
echo "$f done" >> probe.log

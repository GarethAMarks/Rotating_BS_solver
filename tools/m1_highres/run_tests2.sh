#!/bin/bash
cd /home/user/work/m1hr
P=$PWD/down/profiles/bs2d_00030.dat
export OMP_NUM_THREADS=1 TGTS="0.02" NEV=6 NSLIST=120
run(){ TAG=$1 NTH=$2 RMAX=$3 BSTR=$4 GSRC=$5 DAMP=$6 /tmp/pv/bin/python -I m1_modes.py $P >> tests/tests.log 2>&1; }
run _t5 12 60 3 0 0
run _t6 10 60 3 0.05 0.5
run _t7 12 150 4 0.05 0.5
run _t8 12 60 3 0.05 0.5
echo finished2 >> tests/tests.log
nohup ./workerC.sh 2 3 > /dev/null 2>&1 &

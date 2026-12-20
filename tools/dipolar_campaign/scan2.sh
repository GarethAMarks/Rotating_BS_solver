#!/bin/bash
# scan2.sh bgname w k eq targets [extra env]
export PYTHONPATH=/home/user/rotating_bs_solver/tools
n=$1; w=$2; k=$3; eq=$4; T=$5; pf=0; [ $k = 0 ] && [ $eq = 1 ] && pf=1
env $6 EQ=$eq KAZ=$k PF=$pf NEV=6 MAXIT=${MAXIT:-150} OMP_NUM_THREADS=2 /tmp/pv/bin/python /home/user/rotating_bs_solver/tools/eig_spec.py bg_$n/w$w.dat ${NS:-120} ${NTH:-8} $T > out/s2_${n}_w${w}_k${k}_eq${eq}.txt 2>&1

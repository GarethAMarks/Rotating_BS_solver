#!/bin/bash
# leg.sh TAG LEG FIRST LAST STEP CHI0 [K]: follow a mode over stars FIRST..LAST of seg/LEG
cd /home/user/w; t=$1; l=$2; F=()
for n in $(seq $3 $5 $4); do F+=(seg/$l/profiles/bs2d_$(printf %05d $n).dat); done
OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OUTDIR=modes WAIT=${WAIT:-400} NK=${NK:-14} NK0=${NK0:-45} v/bin/python /home/user/rotating_bs_solver/tools/k0_dense/followN.py $t ${7:-0} $6 ${F[@]} >> modes/$t.log 2>&1
echo "$t exit" >> modes/done.log

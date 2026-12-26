#!/bin/bash
# rt.sh NAME K CHI0 NS R B LMAX stars... : followN run with retry (Proca), resumes from its csv
cd /home/user/w; n=$1 k=$2 c=$3; export NS=$4 RMAX=$5 BSTR=$6 LMAX=$7; shift 7
export NTH=$((LMAX/2+4)) LC=1 LD=.5 PIV=8 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OUTDIR=modes NK=14 NK0=30
for a in $(seq 60); do
 while [ $(awk '/MemAvailable/{print int($2/1e6)}' /proc/meminfo) -lt 5 ]; do sleep 3; done
 v/bin/python /home/user/rotating_bs_solver/tools/k0_dense/followN.py $n $k $c "$@" >> modes/$n.log 2>&1 && break; done
echo "$n end" >> modes/done.log

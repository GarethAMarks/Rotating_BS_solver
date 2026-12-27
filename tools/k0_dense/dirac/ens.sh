#!/bin/bash
# ens.sh NAME LEG STAR K PAR CHI NS R B LMAX : energy/flux of the modes next to CHI
cd /home/user/w; while [ $(awk '/MemAvailable/{print int($2/1e6)}' /proc/meminfo) -lt 4 ]; do sleep 2; done
LC=1 LD=.5 PIV=8 NS=$7 RMAX=$8 BSTR=$9 LMAX=${10} NTH=$((${10}/2+4)) NK0=${NKK:-22} FIT=${FIT:-1} IMMAX=1e-2 RAD=$(python3 -c "print('%g,%g'%($8*.5,$8*.85))") OUTDIR=modes OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 v/bin/python /home/user/rotating_bs_solver/tools/k0_dense/sweepP.py $1 seg/$2/profiles/bs2d_$(printf %05d $3).dat $4 $5 $6 2>&1 | grep -v '^#' | cut -d, -f1,4,5,6-16

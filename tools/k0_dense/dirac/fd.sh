#!/bin/bash
# fd.sh NAME D K CHI0 NS R B LMAX FROM STEP TO : followN along a Dirac compact leg from an inner star, with retry
cd /home/user/w; n=$1 d=$2 k=$3 c=$4; export NS=$5 RMAX=$6 BSTR=$7 LMAX=$8; S=$(for i in $(seq $9 ${10} ${11}); do printf 'seg/D%d_dn/profiles/bs2d_%05d.dat ' $d $i; done)
export NTH=$((LMAX/2+4)) PIV=8 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OUTDIR=modes NK=14 NK0=40
for a in $(seq 60); do
 while [ $(awk '/MemAvailable/{print int($2/1e6)}' /proc/meminfo) -lt ${NEED:-5} ]; do sleep 3; done
 v/bin/python /home/user/rotating_bs_solver/tools/k0_dense/followN.py $n $k $c $S >> modes/$n.log 2>&1 && break; done
echo "$n end" >> modes/done.log

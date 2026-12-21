#!/bin/bash
# lane $1 of 2: Lorenz-cure check of Proca k-sector growing modes
cd /home/user/work/lcchk
B=/mnt/project-files/quasi_radial_modes/data/proca/backgrounds
n=0; while read m w k t; do n=$((n+1)); [ $((n%2)) = $1 ] || continue
 env PYTHONPATH=/home/user/rotating_bs_solver/tools KAZ=$k EQ=1 PF=0 GSRC=0.05 DAMP=0.5 RMAX=60 BSTR=2.5 LC=1 LD=0.5 NEV=6 MAXIT=150 OMP_NUM_THREADS=2 \
  /tmp/pv/bin/python /home/user/rotating_bs_solver/tools/eig_spec.py $B/p${m}_w$w/bs2d.dat 100 12 $t > out/lc_m${m}_w${w}_k$k.txt 2>&1
done < jobs.txt

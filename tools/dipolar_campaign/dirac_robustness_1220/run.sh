#!/bin/bash
# lane $1 of 2. configs: B ORD6 120x12 b3 ; C ORD6 120x12 b4 ; D = B + GSRC .05 DAMP .5
cd /home/user/work/dirchk
n=0
for cfg in B C D; do
 case $cfg in B) X="ORD=6 BSTR=3";; C) X="ORD=6 BSTR=4";; D) X="ORD=6 BSTR=3 GSRC=0.05 DAMP=0.5";; esac
 while read f w k eq t; do n=$((n+1)); [ $((n%2)) = $1 ] || continue
  pf=0; [ $k = 0 ] && [ $eq = 1 ] && pf=1
  env PYTHONPATH=/home/user/rotating_bs_solver/tools $X KAZ=$k EQ=$eq PF=$pf RMAX=80 NEV=6 MAXIT=150 OMP_NUM_THREADS=2 \
   /tmp/pv/bin/python /home/user/rotating_bs_solver/tools/eig_spec.py /home/user/work/dip/bg_$f/w$w.dat 120 12 $t > out/${cfg}_${f}_w${w}_k${k}_eq${eq}.txt 2>&1
 done < jobs.txt
done

#!/bin/bash
# R25 b6 pass (finer centre) on the late spiral: fundamental (imag ~.1) + overtone (near zero) in one structure map per star
cd /home/user/work/m1ot
export NTH=12 R=25 B=6 GSRC=0 DAMP=0 NEV=10 OMP_NUM_THREADS=2 TGTS=0.015,0.035,0.015j,0.03j,0.105j
for n in 122 120 124 118 116 123 121 119 125 117 126 115 113 111 109 107 127; do for N in 160 200; do
  f=zk25_00${n}_Ns$N.npz; [ -f $f ] || NS=$N /tmp/pv/bin/python -I mode_struct.py /home/user/work/m1hr/down/profiles/bs2d_00$n.dat $f > ${f%.npz}.log 2>&1
done; echo "$n done" >> runK.log; done
echo finished >> runK.log

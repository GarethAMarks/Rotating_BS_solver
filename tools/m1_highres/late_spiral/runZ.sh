#!/bin/bash
# overtone zero near M_min: every profile 116-126, targets on both axes near zero (mode_struct maps, undamped, R40 b6)
cd /home/user/work/m1ot
export NTH=12 R=40 B=6 GSRC=0 DAMP=0 NEV=10 OMP_NUM_THREADS=3 TGTS=0.004,0.015,0.004j,0.015j
for n in 121 122 120 123 118 124 116 126; do for N in 160 200; do
  [ -f zmap_00${n}_Ns$N.npz ] || NS=$N /tmp/pv/bin/python -I mode_struct.py /home/user/work/m1hr/down/profiles/bs2d_00$n.dat zmap_00${n}_Ns$N.npz > zmap_00${n}_Ns$N.log 2>&1
done; echo "$n done" >> runZ.log; done
echo finished >> runZ.log

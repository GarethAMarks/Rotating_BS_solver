#!/bin/bash
cd /home/user/work/m1ot
for i in 00027 00028 00029 00030 00031; do NS=200 NTH=12 R=100 B=4 GSRC=0.05 DAMP=0.5 TGTS="0.106,0.113,0.12" NEV=8 OMP_NUM_THREADS=2 /tmp/pv/bin/python -I mode_struct.py /home/user/work/m1hr/down/profiles/bs2d_$i.dat map_$i.npz > map_$i.log 2>&1; done
echo finished > map.done

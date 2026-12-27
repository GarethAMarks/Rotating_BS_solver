#!/bin/bash
# full5.sh STAR K PAR GRID TAG SHIFT NK : complete-coverage sweeps. GRID W: R=220 Ns=150 lmax=m+k+14; H: R=260 Ns=185 b=2.7 lmax=m+k+18
cd /home/user/work/quench/gr; d=$1; k=$2; p=$3; L=${d#*_L}; L=${L%%_*}; m=${d:1:1}; N=150 R=220 b=2.5 X=14 need=3500; [ $4 = H ] && N=185 R=260 b=2.7 X=18 need=4200
[ $4 = S ] && N=130 R=400 b=4.5 X=16
LM=$((m+k+X)); tag=$4$5_$k$p; [ -s f5/${d}_$tag.csv ] && exit 0
( flock 9; while [ $(awk '/MemAvailable/{print int($2/1024)}' /proc/meminfo) -lt $need ]; do sleep 1; done; sleep 3 ) 9> f5/.memlock
OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 LAM=$L NS=$N LMAX=$LM NTH=$((LM/2+4)) RMAX=$R BSTR=$b NK=$7 REF=1 EN=1 OUT=f5 SHIFT=$6 /tmp/pv/bin/python sweepL.py $d $d/bs2d.dat $k $p $tag >> f5/logF.txt 2>> f5/err.txt

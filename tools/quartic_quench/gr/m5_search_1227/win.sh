#!/bin/bash
# win.sh LAM K PAR RE : one large-box window (R=220, Ns=150) of the m=5, omega=.90 star with coupling LAM around Re chi = RE -> f5/<star>_<tag>.csv
cd /home/user/work/quench/gr; L=$1; k=$2; p=$3; re=$4; nk=${5:-24}; d=q5_L${L}_w0.90; LM=$((5+k+14)); tag=w${k}${p}_${re#-0.}
if [ ! -f $d/done ] && [ ! -f $d/bs2d.dat ]; then i=10000; [ $L -gt 10050 ] && i=10100; [ $L -gt 10150 ] && i=10200; [ $L -gt 10350 ] && i=10400;  [ $L -lt 9950 ] && i=9900; [ $L -lt 9750 ] && i=9500; ./bg.sh $d 5 $L 0.90 $PWD/q5_L${i}_w0.90/bs2d.dat >/dev/null; fi
[ -f f5/${d}_$tag.csv ] && exit 0
( flock 9; while [ $(awk '/MemAvailable/{print int($2/1024)}' /proc/meminfo) -lt 3500 ]; do sleep 1; done; sleep 3 ) 9> f5/.memlock
OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 LAM=$L NS=150 LMAX=$LM NTH=$((LM/2+4)) RMAX=220 BSTR=2.5 NK=$nk REF=1 EN=1 OUT=f5 SHIFT=${re}+0.0006j timeout 280 /tmp/pv/bin/python sweepL.py $d $d/bs2d.dat $k $p $tag >> f5/log.txt 2>> f5/err.txt

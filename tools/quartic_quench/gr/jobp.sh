#!/bin/bash
# jobp.sh STAR K GRID : one sector (both parities) with the projected angular basis (sweepL.py). Grids 1,2,3: Ns, Lmax up together; G: grid 2 on the finer background; R,S: outer boundary at 250, 400
cd /home/user/work/quench/gr; s=$1; k=$2; g=$3
m=$s; case $s in 9) m=5 d=q5_L10100_w0.90 L=10100 n=90;; 8) m=6 d=q6_L9800_w0.90 L=9800 n=90;; 7) m=5 d=q5_L10200_w0.90 L=10200 n=90;; 1) d=q1_L1000_w0.90 L=1000 n=70;; 2) d=q2_L1000_w0.92 L=1000 n=80;; 3) d=q3_L3000_w0.90 L=3000 n=85;; 4) d=q4_L4000_w0.90 L=4000 n=85;; 5) d=q5_L10000_w0.90 L=10000 n=90;; 6) d=q6_L10000_w0.90 L=10000 n=90;; esac
R=110 b=3 N=85 X=16 bgd=$d EN=1; [ $s -ge 5 ] && N=90
case $g in 1) N=$((N-20)) X=12;; [3M]) N=$((N+25)) X=20;; G) bgd=${d}_fine;; [UWVTQ]) R=220 b=2.5 N=${NW:-150} X=14;; R) R=250 b=4 N=$((N+25)) n=60;; S) R=400 b=4.5 N=$((N+40)) n=60;; esac
case $g in [RS]) [ $m -ge 5 ] && case $k in 1|4|5) exit 0;; esac;; G) n=55 EN=0;; 1) n=65 EN=0;; esac   # G and 1 are only compared with grid 2
LM=$((m+k+X)); SH=-0.015+0.002j; [ $k = 0 ] && SH=0.008+0.002j
case $g in [LM]) SH=-0.052+0.002j n=75; [ $g = M ] && n=50 EN=0;; esac   # L, M: grids 2 and 3 again with the shift lower down, for the modes below the edge of the first sweep
case $g in W) SH=-0.018+0.002j n=75;; T) SH=-0.0525+0.002j n=40;; Q) SH=-0.032+0.002j n=40;; U) SH=-0.060+0.002j n=70;; V) SH=-0.042+0.002j n=75;; esac   # wide box, needed where omega+|Re chi| is high: such modes reach r ~ 2M/(1-(omega+|chi|)^2)
( flock 9; while [ $(awk '/MemAvailable/{print int($2/1024)}' /proc/meminfo) -lt 2500 ]; do sleep 2; done; true ) 9> cp/.memlock   # start one at a time, only with memory free
export MKL_NUM_THREADS=${TH:-1} OMP_NUM_THREADS=${TH:-1} LAM=$L NS=$N NTH=$((LM/2+4)) LMAX=$LM RMAX=$R BSTR=$b NK=$n EN=$EN OUT=cp REF=$([ $k = 1 ] && echo 3 || echo 1) SHIFT=$SH
/tmp/pv/bin/python sweepL.py $d $bgd/bs2d.dat $k eo $g >> cp/log_$g.txt 2>> cp/err_$g.txt

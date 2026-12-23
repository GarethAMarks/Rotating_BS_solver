# scan5.sh LAM K : m=5, omega=.90, both parities, growth only
cd /home/user/work/quench/gr; L=$1; k=$2; d=q5_L${L}_w0.90
MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 LAM=$L NS=85 NTH=$(((k+19)/2+4)) LMAX=$((k+19)) NK=80 REF=1 EN=0 OUT=scan5 SHIFT=-0.02+0.002j timeout 400 /tmp/pv/bin/python sweepL.py $d $d/bs2d.dat $k eo s >> scan5/log.txt 2>> scan5/err.txt

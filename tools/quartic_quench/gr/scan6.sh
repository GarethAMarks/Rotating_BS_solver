# scan6.sh LAM K : m=6, omega=.90, both parities, growth only
cd /home/user/work/quench/gr; L=$1; k=$2; d=q6_L${L}_w0.90
MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 LAM=$L NS=85 NTH=$(((k+20)/2+4)) LMAX=$((k+20)) NK=85 REF=1 EN=0 OUT=scan6 SHIFT=-0.02+0.002j timeout 400 /tmp/pv/bin/python sweepL.py $d $d/bs2d.dat $k eo s >> scan6/log.txt 2>> scan6/err.txt

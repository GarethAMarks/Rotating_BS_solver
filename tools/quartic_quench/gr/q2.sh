export MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 RMAX=100 BSTR=3 OUTDIR=$PWD/out NK=60 SHIFTS="-0.03+0.006j,-0.006+0.003j"
run(){ NS=$2 NTH=$3 LAM=$4 /tmp/pv/bin/python survey.py $1 $1/bs2d.dat $5 $6; }
for L in 160 250 400 600; do run q2_L${L}_w0.92 70 10 $L 1,2,3 e; done
for L in 160 250; do run q1_L${L}_w0.90 70 10 $L 1,2 e; done

export MKL_NUM_THREADS=2 OMP_NUM_THREADS=2 RMAX=110 BSTR=3 OUTDIR=$PWD/out NK=60 SHIFTS="-0.03+0.003j,-0.011+0.002j,0.004+0.002j"
run(){ NS=$2 NTH=$3 LAM=$4 /tmp/pv/bin/python survey.py $1 $1/bs2d.dat $5 $6; }
if [ $1 = a ]; then run q3_L3000_w0.90 70 12 3000 2,3,4,1,5 eo; run q5_L10000_w0.90 80 14 10000 2,3,4,5,6,1 eo; else run q4_L6000_w0.90 75 12 6000 2,3,4,5,1,6 eo; run q6_L10000_w0.90 80 16 10000 2,3,4,5,6,7,1 eo; fi

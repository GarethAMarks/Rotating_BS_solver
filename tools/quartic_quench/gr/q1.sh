export MKL_NUM_THREADS=2 OMP_NUM_THREADS=2 RMAX=100 BSTR=3 OUTDIR=$PWD/out NK=60
P=/tmp/pv/bin/python
run(){ NS=$2 NTH=$3 LAM=$4 $P survey.py $1 $1/bs2d.dat $5 $6; }
run q2_L1000_w0.92 70 10 1000 1,2,3 eo
run q1_L1000_w0.90 70 10 1000 1,2,3 eo
run q2_L3000_w0.92 70 10 3000 2,1,3,4 eo
run q3_L3000_w0.90 70 12 3000 2,3,1,4 eo
run q3_L10000_w0.90 70 12 10000 2,3,1,4,5 eo
run q4_L6000_w0.90 80 12 6000 2,3,1,4,5 eo
run q5_L6000_w0.90 80 14 6000 2,3,4,1,5,6 eo
run q6_L10000_w0.90 80 16 10000 2,3,4,1,5,6,7 eo

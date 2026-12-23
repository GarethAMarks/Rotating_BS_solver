export MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 RMAX=110 BSTR=3 OUTDIR=$PWD/out NK=60 SHIFTS="-0.031+0.002j,-0.011+0.002j" NS=70 NTH=12 STOP=1
m=$1; shift
for L in $*; do for s in "4 o" "3 e" "3 o" "2 e" "2 o" "4 e" "5 e" "5 o" "1 e" "1 o"; do set -- $s; LAM=$L /tmp/pv/bin/python survey.py q${m}_L${L}_w0.90 q${m}_L${L}_w0.90/bs2d.dat $1 $2; grep "q${m}_L${L}_" out/survey.txt | tail -n1 | grep -q none || break; done; done

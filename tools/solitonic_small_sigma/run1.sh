# r.sh NAME BG SIGMA K SHIFT RMAX NS NTH NMET : one run, prints growing modes and those with Im > -1e-3
OMP_NUM_THREADS=${TH:-4} MKL_NUM_THREADS=${TH:-4} SIGMA=$3 RMAX=$6 BSTR=1 NK0=${NK:-50} FIT=${FIT:-0} NS=$7 NTH=$8 NMET=$9 ${PY:-python3} $(dirname $0)/../solitonic_1223_k2/scan_truncated.py $1 $2 $4 $5 > gr/$1.log 2>&1
echo "$1 Ns$7 Nth$8 met$9 $(grep '\*' gr/$1.log | grep -o 'chi.*gv [^ ]*'|tr '\n' ' ') | $(grep 'gv' gr/$1.log | grep -v '\*' | awk '$4+0>-1e-3 && $6+0<.05{printf "%s%s ",$3,$4}') | $(tail -n 1 gr/$1.log | grep -o ' [0-9]*s$')"

# run4.sh TAG NS R B SHIFTS NK LABEL PATH NTH
export NS=$2 RMAX=$3 BSTR=$4 NK=$6 NTH=$9 DMAX=.06 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
/tmp/pv/bin/python smapt.py $1 $5 $8 > log/${1}_$7.log 2>&1

# run3.sh TAG NS R B SHIFTS NK LABEL PROFILE_OR_PATH
export NS=$2 RMAX=$3 BSTR=$4 NK=$6 NTH=10 DMAX=.05 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
/tmp/pv/bin/python smap.py $1 $5 $8 > log/${1}_$7.log 2>&1; echo $1 $7 $(tail -1 log/${1}_$7.log | cut -c1-60)

# run2.sh TAG NS R B SHIFTS NK PROF...
case $1 in D05*) export DAMP=.05;; D3*) export DAMP=.3;; G05*) export GSRC=.05;; GD*) export GSRC=.05 DAMP=.5;; esac
t=$1; export NS=$2 RMAX=$3 BSTR=$4 NK=$6 NTH=${NTH:-12} DMAX=.05 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1; s=$5; shift 6
/tmp/pv/bin/python smap.py $t $s "$@" > log/${t}_$1.log 2>&1; echo "$t $1 $(awk '/chi/&&$2>.002&&$2<.095&&$9>.25{printf "%s(%s,%s,gv%s) ",$2,$3,$9,$7}' log/${t}_$1.log)"

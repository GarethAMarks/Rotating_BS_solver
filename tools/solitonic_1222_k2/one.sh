# one.sh name bg Ns Nth targets [extra env]
n=$1; shift; bg=$1; Ns=$2; Nth=$3; T=$4; shift 4
env KAZ=${KAZ:-2} GSRC=${GSRC:-0} DAMP=${DAMP:-0} ORD=6 MAXIT=${MAXIT:-100} NEV=${NEV:-8} RMAX=${RMAX:-60} BSTR=${BSTR:-3} OMP_NUM_THREADS=2 MKL_NUM_THREADS=2 "$@" /tmp/pv/bin/python /home/user/rotating_bs_solver/tools/eig_spec.py /home/user/sol/bg/$bg/bs2d.dat $Ns $Nth $T > /home/user/sol/out/$n.txt 2>&1

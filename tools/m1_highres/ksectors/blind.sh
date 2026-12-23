B=$1; shift
for t in "$@"; do echo "target $t"; NEV=${NEV:-4} TOL=1e-8 /tmp/pv/bin/python -I t1.py $B ${GRID:-120 12 60 5} "$t" | grep chi; done

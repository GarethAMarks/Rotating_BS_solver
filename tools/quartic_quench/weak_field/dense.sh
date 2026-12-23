export OMP_NUM_THREADS=1 CUT=1e-8
P=/tmp/pv/bin/python
( $P scan.py 2 44 12 60:3000:60 d 3; $P scan.py 4 48 13 900:12000:30 d 5 ) > d1.log 2>&1 &
( $P scan.py 3 46 12 300:6000:45 d 4; $P scan.py 5 50 14 2300:20000:22 d 6 ) > d2.log 2>&1 &
wait

export OMP_NUM_THREADS=1 CUT=1e-8
P=/tmp/pv/bin/python
$P scan.py 2 60 16 174:174.1:1 h 7
$P scan.py 3 56 15 1656:1657:1 h 9
$P scan.py 4 56 16 6180:6181:1 h 11
$P scan.py 5 56 17 16586:16587:1 h 13
$P scan.py 6 56 18 18880:18881:1 h 15
$P scan.py 6 60 18 3465:3466:1 i 3
$P scan.py 4 60 17 984.1:985:1 i 3

export IREF=4 PIV=13,10,8 DROP=0
while [ ! -e log/Q7 ]; do sleep 3; done
for s in 135 134 133 131 130 129; do echo "10 k10 170 20 8 .0005+.0560j 24 $s $PWD/bgc/${s}u/bs2d.dat 14"; done | xargs -P2 -L1 sh -c 'ORD=$0 exec bash run4t.sh "$@"'
for s in a30 a24 a27 148 a28 a26 a29 a25 a22; do echo "12 k12 220 16 7.9 .0005+.0460j 12 $s $PWD/bgc/${s}u/bs2d.dat 14"; done | xargs -P1 -L1 sh -c 'ORD=$0 exec bash run4t.sh "$@"'
touch log/Q8

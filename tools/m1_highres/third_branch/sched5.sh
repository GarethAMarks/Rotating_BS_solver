export IREF=4 PIV=10,13,8 DROP=0
while pgrep -f "smapt.py k12" >/dev/null; do sleep 2; done
for s in a27 a24 148; do echo "12 k12 220 16 7.9 .0005+.0460j 10 $s $PWD/bgc/${s}u/bs2d.dat 14"; done | xargs -P1 -L1 sh -c 'ORD=$0 exec bash run4t.sh "$@"'
touch log/Q8

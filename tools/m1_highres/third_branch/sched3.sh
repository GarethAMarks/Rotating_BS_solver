export IREF=4 PIV=13,10,8 DROP=0 
L="a24 136 148 a30 a27 140 a18 144 151 132 146 a20 142 150 152 a22 a26 145 147 149 138 a19 a21 a23 a25 a28 a29 143 141 139 137 128"
for s in $L; do n=".0005+.0560j 14"; case $s in 136|137|138|139|140|141|142|143|132|144|145|146) n=".0005+.0560j 20";; 128) n=".0005+.0600j 24";; a*) n=".0005+.0460j 12";; esac
 grep -q chi log/k10_$s.log 2>/dev/null || echo "10 k10 170 20 8 $n $s $PWD/bgc/${s}u/bs2d.dat 14"; done > l42
xargs -P2 -L1 sh -c 'ORD=$0 exec bash run4t.sh "$@"' < l42; touch log/Q7

#!/bin/bash
# chain.sh m w0 initstar : ramp lambda to 3000 at omega .92
m=$1; prev=$2
for L in 160 250 400 600 1000 1500 2000 3000; do gr/bg.sh q${m}_L${L}_w0.92 $m $L 0.92 $prev 300 ${3:-31}; prev=$PWD/gr/q${m}_L${L}_w0.92/bs2d.dat; done

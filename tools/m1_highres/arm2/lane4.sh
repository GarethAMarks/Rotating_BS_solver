#!/bin/bash
# lane4.sh R b NS BG1 TAG1 BG2 TAG2 ... : modes on explicit backgrounds
cd /home/user/work/m1far; R=$1; Bb=$2; N=$3; shift 3
export TGTS=0.015j,0.035j,0.055j,0.075j,0.1j
while [ $# -gt 1 ]; do ./probe2.sh $1 $2 $R $Bb $N; echo "$2 R$R b$Bb $N lane4 done" >> lane4.log; shift 2; done

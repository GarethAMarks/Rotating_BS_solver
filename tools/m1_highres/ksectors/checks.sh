#!/bin/bash
# checks.sh FILE NTH NS R B  -- re-solve every 8th model of FILE at another grid; output chk_<tag>.txt
F=$1; NTH=$2; NS=$3; R=$4; B=$5; TAG=$6
awk 'NR%8==1 && $1!~/^#/' $F | while read key w re im rest; do
  leg=${key%_*}; idx=${key#*_}; bg=/home/user/work/m1hr/$leg/profiles/bs2d_$idx.dat
  set -- $rest; g=$2
  r=${R:-auto}; if [ "$r" = auto ]; then r=$(echo $rest | grep -o 'R[0-9.]*' | tr -d R); fi
  b=${B:-auto}; if [ "$b" = auto ]; then b=$(echo $rest | grep -o ' b[0-9.]*' | tr -d ' b'); fi
  ns=${NS:-auto}; if [ "$ns" = auto ]; then ns=$(echo $rest | grep -o 'Ns[0-9]*' | tr -d Ns); fi
  t=$(/tmp/pv/bin/python -I -c "import math;a=$re;b=$im;print(complex(a,b+0.3*math.hypot(a,b)))")
  res=$(NEV=2 TOL=1e-8 /tmp/pv/bin/python -I /home/user/work/m1k2/t1.py $bg $ns $NTH $r $b "$t" | head -1)
  echo "$key $w $re $im | Ns$ns Nth$NTH R$r b$b | $res" >> chk_$TAG.txt
done

#!/bin/bash
# re-solve every 3rd coarse-grid (R60 b5) unstable-branch model of k=$1 on Ns160 Nth16 R40 b6
K=$1
grep "R60 b5" k${K}_fwd.txt | awk 'NR%3==1' | while read key w re im rest; do
  idx=${key#*_}; bg=/home/user/work/m1hr/down/profiles/bs2d_$idx.dat
  t=$(/tmp/pv/bin/python -I -c "print(complex($re,$im*1.3))")
  res=$(KAZ=$K NEV=1 TOL=1e-8 /tmp/pv/bin/python -I t1.py $bg 160 16 40 6 "$t" | head -1)
  echo "$key $w $re $im | $res" >> fine_k$K.txt
done

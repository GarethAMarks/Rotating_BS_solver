#!/bin/bash
cd /home/user/work/m1hr
while pgrep -f "[r]un_spiral.sh" >/dev/null; do sleep 20; done
export OMP_NUM_THREADS=1 NEV=6 NSLIST=120 TAG=_b NTH=10 BSTR=4
for it in 00015:0.0065 00025:0.0036 00030:0.0021 00033:0.0012; do i=${it%:*}; T=${it#*:}
  R=$(grep -o ' R [0-9]*' modes/up_${i}_Ns120.txt | awk '{print 2*$2}')
  w=$(head -1 modes/up_${i}_Ns120.txt | awk '{print $5}')
  RMAX=$R TGTS=$T /tmp/pv/bin/python -I m1_modes.py $PWD/up/profiles/bs2d_$i.dat >> tests/box.log 2>&1
done
echo finished >> tests/box.log

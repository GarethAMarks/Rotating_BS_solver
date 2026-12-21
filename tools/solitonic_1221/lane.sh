#!/bin/bash
# lane.sh jobfile : runs lines "name ENV=.. ENV=.. | bgdir | Ns | Nth | targets" sequentially
J=$1; D=/home/user/sol; P=/mnt/project-files/quasi_radial_modes/data/solitonic_1221/raw
mkdir -p $P
while IFS='|' read -r name envs bg ns nth tg; do
  [ -z "$name" ] && continue; name=$(echo $name); [ "${name:0:1}" = "#" ] && continue
  [ -s $D/out/$name.txt ] && grep -q DONE $D/out/$name.txt && continue
  echo "start $name $(date -u +%H:%M)" >> $D/logs/$(basename $J).log
  env $envs OMP_NUM_THREADS=2 MKL_NUM_THREADS=2 /tmp/pv/bin/python /home/user/rotating_bs_solver/tools/eig_spec.py $D/bg/$(echo $bg)/bs2d.dat $(echo $ns) $(echo $nth) $(echo $tg) > $D/out/$name.txt 2>&1
  echo "DONE rc=$? $envs" >> $D/out/$name.txt
  cp $D/out/$name.txt $P/
done < $J
echo "lane finished $(date -u +%H:%M)" >> $D/logs/$(basename $J).log

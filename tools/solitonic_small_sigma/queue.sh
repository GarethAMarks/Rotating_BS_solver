# lane.sh LIST: "NAME BG SIGMA K SHIFT RMAX NS NTH NMET [ENV..]" one line per run, results to res2.txt
while true; do L=$(flock /tmp/q2.lock bash -c 'l=$(head -1 '$1'); sed -i 1d '$1'; echo "$l"'); [ -z "$L" ] && break
set -- $1 $L; env ${11} ${12} ${13} ${14} ${15} TH=2 NK=${NK:-50} bash $(dirname $0)/run1.sh $2 $3 $4 $5 $6 $7 $8 $9 ${10} >> res2.txt 2>&1; done

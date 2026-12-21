#!/bin/bash
cd /home/user/work/m1hr
if ! pgrep -f "rotating_bs_solver rotating_bs.par" >/dev/null && ! grep -q "Rotating solve completed\|stopping" down/solver.log; then echo "solver died: restart needed"; fi
pgrep -f "worker.sh" >/dev/null || grep -q finished modes/worker0.log || { for W in 0 1 2 3; do nohup ./worker.sh $W 4 > /dev/null 2>&1 & done; echo relaunched workers; }
pgrep -f "workerD.sh" >/dev/null || grep -q finished modes/workerD0.log 2>/dev/null || { for W in 0 1; do nohup ./workerD.sh $W 2 > /dev/null 2>&1 & done; echo relaunched D; }
D=/mnt/project-files/quasi_radial_modes/data/m1_highres; mkdir -p $D/modes $D/backgrounds
cp modes/*.txt $D/modes/ 2>/dev/null; for l in up down; do cp $l/families2d.dat $D/backgrounds/families2d_$l.dat 2>/dev/null; cp $l/rotating_bs.par $D/backgrounds/rotating_bs_$l.par; done
pgrep -f "workerE.sh" >/dev/null || grep -q finished modes/workerE0.log 2>/dev/null || { nohup ./workerE.sh 0 1 > /dev/null 2>&1 & echo relaunched E; }
pgrep -f "workerF.sh" >/dev/null || grep -q finished modes/workerF0.log 2>/dev/null || { for W in 0 1; do nohup ./workerF.sh $W 2 > /dev/null 2>&1 & done; echo relaunched F; }
pgrep -f "workerG.sh" >/dev/null || grep -q finished modes/workerG0.log 2>/dev/null || { for W in 0 1; do nohup ./workerG.sh $W 2 > /dev/null 2>&1 & done; echo relaunched G; }

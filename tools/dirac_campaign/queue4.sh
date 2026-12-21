#!/bin/bash
cd /home/user/work/dirac; PY=/tmp/pv/bin/python
sync() { cp out/*.txt /mnt/project-files/quasi_radial_modes/data/dirac/raw/ 2>/dev/null; }
while pgrep -f queue3.sh >/dev/null; do sleep 30; done
NEV=4 $PY trace.py d5 2 "0.70 0.65 0.60 0.55" 0.0790+0.0200j ; sync
NEV=4 $PY trace.py d11 2 "0.70 0.65 0.60 0.55" 0.0569+0.0175j 120 12; sync
# convergence spot checks
NEV=4 FOLLOW=0 $PY trace.py d7 2 "0.60" 0.10767+0.01827j 120 12; sync
NEV=4 FOLLOW=0 $PY trace.py d5 2 "0.75" 0.0790+0.0200j 120 12; sync
NEV=4 FOLLOW=0 $PY trace.py d11 2 "0.75" 0.0569+0.0175j 140 14; sync
NEV=4 FOLLOW=0 $PY trace.py d3 2 "0.80" 0.0951+0.0317j 120 12; sync
echo Q4 DONE

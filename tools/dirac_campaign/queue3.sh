#!/bin/bash
cd /home/user/work/dirac; PY=/tmp/pv/bin/python
sync() { cp out/*.txt /mnt/project-files/quasi_radial_modes/data/dirac/raw/ 2>/dev/null; }
okw() { head -1 $1 | python3 -c "import sys,re; w=float(re.search(r' omega=([0-9.eE+-]+)',sys.stdin.read()).group(1)); sys.exit(0 if abs(w-$2)<1e-6 else 1)"; }
waitbg() { while ! { [ -f bg/$1/w$2/bs2d.dat ] && okw bg/$1/w$2/bs2d.dat $2 && ! pgrep -f "bgchain.sh $1 " >/dev/null; }; do sleep 60; done; }
# k=0 redo at .50 (earlier runs may have read an intermediate profile)
NEV=8 FOLLOW=0 OUTSUF= $PY trace.py d5 0 "0.50" 0.0215 ; NEV=8 FOLLOW=0 $PY trace.py d7 0 "0.50" 0.016
NEV=8 FOLLOW=0 $PY trace.py d9 0 "0.50" 0.016 120 12; sync
# m=11/2 k=0
waitbg d11 0.50
NEV=8 $PY trace.py d11 0 "0.70 0.65 0.60 0.55 0.50" 0.016 120 12; sync
# bar modes: locate at .75 then follow
NEV=4 TGTS="0.05+0.012j,0.03+0.008j" OUTSUF=_bar $PY scan_k2.py d5 "0.75" 100 8; sync
NEV=4 TGTS="0.08+0.025j,0.06+0.02j" OUTSUF=_bar $PY scan_k2.py d11 "0.75" 120 12; sync
NEV=4 KAZ=2 $PY trace.py d7 2 "0.70 0.65 0.60 0.55" 0.0555+0.0113j ; sync
NEV=4 KAZ=2 $PY trace.py d9 2 "0.70 0.65 0.60 0.55" 0.0688+0.0192j 120 12; sync
echo Q3 DONE

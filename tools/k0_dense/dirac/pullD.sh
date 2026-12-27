#!/bin/bash
# pull.sh LIST: take lines "M BRANCH K CHI0 STEP WAY" from LIST one at a time until empty (several may run on one list; append with >>)
cd /home/user/w; while :; do
 l=$(flock $1.lock bash -c "n=\$(cat $1.n 2>/dev/null || echo 0); n=\$((n+1)); s=\$(sed -n \${n}p $1); [ -n \"\$s\" ] && echo \$n > $1.n; echo \"\$s\"")
 [ -z "$l" ] && break
 v/bin/python tools/traceD.py $l >> trace.log 2>&1; echo "$l done" >> modes/done.log
done

#!/bin/bash
# snapshot bs2d.dat whenever it changes; name by omega in header
cd /home/user/aud/sol1; last=""
while pgrep -x rotating_bs_sol >/dev/null || [ -z "$last" ]; do
  if [ -s bs2d.dat ]; then s=$(stat -c %Y bs2d.dat); if [ "$s" != "$last" ]; then sleep 3; w=$(head -1 bs2d.dat | grep -o "omega=[0-9.]*" | cut -d= -f2); k=$(head -1 bs2d.dat | grep -o "kappa=[0-9.]*" | cut -d= -f2); cp bs2d.dat snaps/bs2d_k${k}_w${w}.dat; last=$s; fi; fi
  sleep 5
done

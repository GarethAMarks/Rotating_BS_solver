cd /home/user/spot/$1; last=""
OMP_NUM_THREADS=1 /home/user/rotating_bs_solver/rotating_bs_solver p.par > solver.log 2>&1 & pid=$!
while kill -0 $pid 2>/dev/null; do if [ -s bs2d.dat ]; then s=$(stat -c %Y bs2d.dat); if [ "$s" != "$last" ]; then sleep 1; w=$(head -1 bs2d.dat | grep -o "omega=[0-9.]*" | cut -d= -f2); cp bs2d.dat snaps/w$w.dat; last=$s; fi; fi; sleep 1; done
w=$(head -1 bs2d.dat | grep -o "omega=[0-9.]*" | cut -d= -f2); cp bs2d.dat snaps/w$w.dat; tail -1 solver.log

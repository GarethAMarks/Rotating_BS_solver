cd /home/user/work/quench/gr
(p=$PWD/se1_L140_w0.897/bs2d.dat; for L in 144 148 152 156; do ./bg.sh se1_L${L}_w0.897 1 $L 0.897 $p; done) >/dev/null &
(p=$PWD/se1_L110_w0.897/bs2d.dat; for L in 100 120 50; do ./bg.sh se1_L${L}_w0.897 1 $L 0.897 $p; p=$PWD/se1_L${L}_w0.897/bs2d.dat; done) > /dev/null & wait

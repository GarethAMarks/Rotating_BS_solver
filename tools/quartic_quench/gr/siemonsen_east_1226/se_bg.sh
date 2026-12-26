cd /home/user/work/quench/gr
sed 's/continuation_mode = omega/&/' bg.sh > /dev/null
i=$PWD/q1_L400_w0.90/bs2d.dat; I=$PWD/q1_L160_w0.90/bs2d.dat
(./bg.sh se1_L500_w0.897 1 500 0.897 $i; ./bg.sh se1_L300_w0.897 1 300 0.897 $PWD/q1_L250_w0.90/bs2d.dat 300 31; ./bg.sh se1_L200_w0.897 1 200 0.897 $I ) &
(./bg.sh se1_L160_w0.897 1 160 0.897 $I; ./bg.sh se1_L133_w0.897 1 133.2 0.897 $PWD/se1_L160_w0.897/bs2d.dat;./bg.sh se1_L110_w0.897 1 110 0.897 $PWD/se1_L133_w0.897/bs2d.dat; ./bg.sh se1_L140_w0.897 1 140 0.897 $PWD/se1_L160_w0.897/bs2d.dat) &
./bg.sh se1_L1000_w0.897 1 1000 0.897 $PWD/q1_L1000_w0.90/bs2d.dat & wait
./bg.sh se1_L500_w0.897_fine 1 500 0.897 $PWD/se1_L500_w0.897/bs2d.dat 450 45

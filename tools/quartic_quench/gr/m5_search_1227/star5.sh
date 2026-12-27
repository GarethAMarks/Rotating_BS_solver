cd /home/user/work/quench/gr; L=$1; d=q5_L${L}_w0.90; [ -d $d ] && exit; i=10000; [ $L -gt 10050 ] && i=10100; [ $L -gt 10150 ] && i=10200; [ $L -gt 10250 ] && i=10300; [ $L -gt 10350 ] && i=10400; [ $L -gt 10450 ] && i=10500; [ $L -lt 9950 ] && i=9900; [ $L -lt 9850 ] && i=9800; [ $L -lt 9700 ] && i=9500
./bg.sh $d 5 $L 0.90 $PWD/q5_L${i}_w0.90/bs2d.dat > /dev/null

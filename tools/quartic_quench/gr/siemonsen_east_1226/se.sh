# se.sh LAM STAR K PAR NS RMAX BSTR X SHIFT NK TAG
cd /home/user/work/quench/gr; mkdir -p se; LM=$((1+$3+$8)); 
OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 LAM=$1 NS=$5 RMAX=$6 BSTR=$7 LMAX=$LM NTH=$((LM/2+4)) NK=${10} REF=3 EN=1 OUT=se SHIFT=$9 timeout 280 /tmp/pv/bin/python -u /home/user/rotating_bs_solver/tools/quartic_quench/gr/sweepL.py $2 $2/bs2d.dat $3 $4 ${11}_$3$4 >> se/log.txt 2>> se/err.txt

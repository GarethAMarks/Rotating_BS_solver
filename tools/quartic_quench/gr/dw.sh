# dw.sh STARDIR K PAR NS RMAX BSTR X SHIFT TAG : one large-box sweep on a second grid; prints conjugate pairs. LMAX=m+k+X
d=$1; m=${d:1:1}; L=${d#*_L}; L=${L%%_*}; LM=$((m+$2+$7)); tag=$9_$2$3
OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 LAM=$L NS=$4 LMAX=$LM NTH=$((LM/2+4)) RMAX=$5 BSTR=$6 NK=30 REF=1 EN=1 OUT=diag SHIFT=$8 timeout 400 /tmp/pv/bin/python sweepL.py $d $d/bs2d.dat $2 $3 $tag > /dev/null 2>diag/err_$tag.txt
/tmp/pv/bin/python pairs.py diag/${d}_$tag.csv

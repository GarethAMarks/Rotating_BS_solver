X="LC=1 LD=0.5 GSRC=0.05 DAMP=0.5 RMAX=80 BSTR=3"
K0="0.005,0.02,0.01j,0.03+0.015j,0.05+0.02j"; K1="-0.04+0.01j,0.04+0.01j,-0.08+0.02j,0.08+0.02j,0.005j"; K2="-0.04+0.015j,-0.08+0.02j,0.04+0.015j,0.08+0.02j,0.01j"
kk(){ [ $1 = 0 ] && echo $K0 || ([ $1 = 1 ] && echo $K1 || echo $K2); }
if [ "$1" = A ]; then
 while pgrep -f "eig_spec.py bg_pr0/w0.90.dat" >/dev/null; do sleep 10; done
 PRE=cu ./scan2.sh pr0 0.90 1 -1 $K1 "$X"; PRE=cu ./scan2.sh pr0 0.90 2 1 $K2 "$X"; PRE=cu ./scan2.sh pr0 0.90 2 -1 $K2 "$X"
 for k in 0 1 2; do for eq in 1 -1; do PRE=cu PFO=0 ./scan2.sh pr1 0.90 $k $eq $(kk $k) "$X"; done; done
else
 for w in 0.76 0.81; do for k in 0 1 2; do for eq in -1 1; do PRE=cu NTH=12 PFO=0 ./scan2.sh pr1 $w $k $eq $(kk $k) "$X"; done; done; done
fi

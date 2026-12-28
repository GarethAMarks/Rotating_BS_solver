# one.sh NAME M K CHI NS R B LMAX first last step
cd /home/user/w; F=$(for n in $(seq $9 ${11} ${10}); do printf "fam/q$2/profiles/bs2d_%05d.dat " $n; done)
NS=$5 RMAX=$6 BSTR=$7 LMAX=$8 NTH=$(($8/2+4)) NK=14 NK0=40 PIV=8 OUTDIR=modes OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 v/bin/python /home/user/rotating_bs_solver/tools/k0_dense/followN.py $1 $3 $4 $F | cut -c1-120

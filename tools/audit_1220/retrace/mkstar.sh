#!/bin/bash
# mkstar.sh m target  -> bg/mfam<m>_w<target>/bs2d.dat via omega march from nearest higher snapshot
m=$1; t=$2; d=/home/user/spot/fam$m; o=/home/user/spot/bg/mf${m}_w$t; [ -s $o/bs2d.dat ] && exit 0
src=$(ls $d/snaps | sed 's/^w//; s/.dat$//' | awk -v t=$t '$1+0>=t+0' | sort -g | head -1)
mkdir -p $o/run; cd $o/run
sed -e '/^continuation_mode/d' -e '/^omega_target/d' -e '/^rot_omega_stop/d' -e '/^delta_omega/d' -e '/^rot_seed/d' -e '/^kappa_target/d' $d/p.par > p.par
cat >> p.par <<EOP
continuation_mode = omega
init_file = $d/snaps/w$src.dat
kappa = 25.1327412287
omega_target = $src
delta_omega = 0.0025
rot_omega_stop = $t
EOP
OMP_NUM_THREADS=1 /home/user/rotating_bs_solver/rotating_bs_solver p.par > log 2>&1
w=$(head -1 bs2d.dat | grep -o "omega=[0-9.]*" | cut -d= -f2)
if awk -v a=$w -v b=$t 'BEGIN{exit !((a-b)^2<1e-12)}'; then cp bs2d.dat $o/bs2d.dat; echo "m$m $t ok (from $src) $(grep 'omega step' log | tail -1 | grep -o 'M = [0-9.]*')"; else echo "m$m $t FAIL (got $w)"; fi

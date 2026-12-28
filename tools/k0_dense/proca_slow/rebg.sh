# rebg.sh STAR NR NTH DIR : re-solve one star of bg/$DIR at the same frequency on a finer grid; result bgf/NTH/profiles/bs2d_STAR.dat
s=$1; S=bg/$4/profiles/bs2d_$s.dat; w=$(head -1 $S | sed 's/.* omega=\([0-9.]*\).*/\1/'); D=bgf/$3_$s; mkdir -p $D bgf/$4_$3/profiles
sed -e "s/^Nr = .*/Nr = $2/;s/^Ntheta.*/Ntheta = $3/;s#^init_file.*#init_file = $PWD/$S#;s/^omega_target.*/omega_target = $w/" rebg.par | grep -v rot_omega_stop > $D/p.par; awk "BEGIN{printf \"rot_omega_stop = %.8f\n\",$w+1e-5}" >> $D/p.par
(cd $D; OMP_NUM_THREADS=1 /home/user/rotating_bs_solver/rotating_bs_solver p.par > log 2>&1); grep -q "^.ok" $D/log && cp $D/bs2d.dat bgf/$4_$3/profiles/bs2d_$s.dat; grep "initial star" $D/log; rm -f $D/bs2d*.dat

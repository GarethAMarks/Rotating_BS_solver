# bgc.sh LABEL INITFILE NR NTH : re-solve a stored star on a finer grid at its own omega
d=/home/user/work/m1q/bgc/$1; mkdir -p $d/out; w=$(head -1 $2 | grep -o ' omega=[0-9.]*' | cut -d= -f2)
sed -e "s/^Nr = .*/Nr = $3/;s/^Ntheta = .*/Ntheta = $4/" -e "s/^omega_target.*/omega_target = $w/;s/^rot_omega_stop.*/rot_omega_stop = $w/" -e "s#^init_file.*#init_file = $2#" /home/user/work/m1hr/bgres/f00128/rotating_bs.par > $d/rotating_bs.par
(cd $d; OMP_NUM_THREADS=1 timeout 560 /home/user/rotating_bs_solver/rotating_bs_solver rotating_bs.par > solver.log 2>&1); echo $1 $(tail -n1 $d/families2d.dat | cut -c1-90)

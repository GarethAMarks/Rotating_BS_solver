# star halfway in omega between down-leg profiles p and p+1: start from p+1, one step down in omega
p=$1; q=$((p+1)); D=/home/user/work/m1hr/down/profiles; d=/home/user/work/m1q/mid/bs_$p; mkdir -p $d/out; read w dw <<< $(python3 -c "
import re
f=lambda i: float(re.search(r' omega=([0-9.]+)',open('$D/bs2d_%05d.dat'%i).readline())[1])
print(.5*(f($p)+f($q)),.5*(f($q)-f($p)))")
sed -e 's/^Nr = .*/Nr = 300/;s/^Ntheta = .*/Ntheta = 41/;s/^rot_max_steps.*/rot_max_steps = 3/;/^delta_omega/d' -e "s/^omega_target.*/omega_target = $w/;s/^rot_omega_stop.*/rot_omega_stop = $w/" -e "s#^init_file.*#init_file = $D/bs2d_00$q.dat#" /home/user/work/m1hr/bgres/f00128/rotating_bs.par > $d/rotating_bs.par; echo "delta_omega = $dw" >> $d/rotating_bs.par
(cd $d; OMP_NUM_THREADS=1 timeout 500 /home/user/rotating_bs_solver/rotating_bs_solver rotating_bs.par > solver.log 2>&1); echo $p $w $(tail -n1 $d/families2d.dat | cut -c1-70) $(head -1 $d/bs2d.dat | grep -o 'omega=.*')

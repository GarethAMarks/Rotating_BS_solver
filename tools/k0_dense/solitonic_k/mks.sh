#!/bin/bash
# mks.sh M TAG INIT NTH OMEGA0 DOMEGA DSMAX NMAX OMIN OMAX : solitonic sigma_0 = .05, every star kept
o=/home/user/k/sol/$2; mkdir -p $o/profiles; cd $o
sed -e "s/^m_azimuthal.*/m_azimuthal = $1/;s/^Ntheta.*/Ntheta = $4/;s/^omega_target.*/omega_target = $5/;s/^delta_omega.*/delta_omega = $6/;s/^arclength_ds_max.*/arclength_ds_max = $7/;s/^arclength_max_steps.*/arclength_max_steps = $8/;s/^arclength_omega_max.*/arclength_omega_max = ${10}/;/^init_file/d;/^kappa =/d" /home/user/k/sol/s1_dn/p.par > p.par
printf "kappa = 25.132741228718345\narclength_omega_min = $9\ninit_file = $3\n" >> p.par
s=$(date +%s); OMP_NUM_THREADS=1 BS_PROFILE_EACH=1 /home/user/w/solver p.par > log 2>&1
echo "$2 n=$(ls profiles|wc -l) $(( $(date +%s)-s ))s $(tail -1 log|cut -c1-120)"

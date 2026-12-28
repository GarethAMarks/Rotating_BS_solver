# up.sh NAME BASE.par : weak-field leg from omega .95 to .997, fixed radial map, every star saved
cd /home/user/w/lobe; n=$1_up; mkdir -p $n/profiles
{ grep -v '^ *#' $2 | sed 's/ *#.*//' | grep -v '^ *$' | grep -v '^\(output_prefix\|quiet\|radial_\|delta_omega\|arclength_omega\|arclength_max\|arclength_ds\|light_rings\|ergoregion\|Nr\|Ntheta\|linear_precond\|regrid\)'
cat <<P
delta_omega = -0.005
arclength_omega_max = 0.9965
arclength_max_steps = 40
arclength_ds_max = 0
radial_grid = compactified
radial_scale = 20
Nr = 300
Ntheta = 31
linear_preconditioner = lu
P
} > $n/p.par
cd $n; OMP_NUM_THREADS=1 BS_PROFILE_EACH=1 timeout 3600 /home/user/w/src/rotating_bs_solver p.par > log 2>&1; echo "$n done $(tail -n1 log | cut -c1-120)" >> ../bg.log

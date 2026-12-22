#!/bin/bash
# chain.sh M NR NTH W0 "targets..." [seed overrides...]: omega-mode chain for solitonic m=M; saves bg/smM_wT/bs2d.dat
M=$1; NR=$2; NTH=$3; W0=$4; TG=$5; shift 5; EXTRA="$*"
D=/home/user/sol; S=/tmp/solbuild/rotating_bs_solver
base() { cat <<P
sequence_mode = rotating
continuation_mode = omega
potential = solitonic
matter = scalar
sigma = 0.05
m_azimuthal = $M
Nr = $NR
Ntheta = $NTH
radial_grid = adaptive
radial_scale = 5
radial_scale_min_mass = 0.03
radial_log_fraction = 0.45
radial_cluster_fraction = 0.15
kappa_target = 25.132741228718345
delta_omega = 0.01
first_law_tol = 0.05
wall_resolution_tol = 0.5
max_newton_iters = 60
light_rings = 0
ergoregion = 0
rot_max_steps = 400
delta_kappa = 1.0
P
}
prev=""; pw=$W0
for t in $TG; do
  out=$D/bgx/sm${M}_w${t}_${NR}x${NTH}; [ -s $out/bs2d.dat ] && { prev=$out/bs2d.dat; pw=$t; continue; }
  r=$D/runs/x_sm${M}_w${t}_${NR}x${NTH}; mkdir -p $r; cd $r
  { base; echo "omega_target = $pw"; echo "rot_omega_stop = $(python3 -c "print($t-1e-6)")";
    if [ -z "$prev" ]; then echo "$EXTRA" | tr ';' '\n'; else echo "init_file = $prev"; fi; } > p.par
  timeout 7200 $S p.par > log 2>&1
  w=$(head -1 bs2d.dat 2>/dev/null | grep -o " omega=[0-9.]*" | cut -d= -f2)
  echo "$(date -u +%H:%M) m$M target $t got $w $(grep 'omega step' log | tail -1 | grep -o 'M = [0-9.]*')" >> $D/logs/chain_m$M.log
  if python3 -c "import sys; sys.exit(0 if abs(float('${w:-9}')-$t)<1e-4 else 1)"; then mkdir -p $out; cp bs2d.dat $out/; prev=$out/bs2d.dat; pw=$t; else echo "FAILED at $t" >> $D/logs/chain_m$M.log; break; fi
done

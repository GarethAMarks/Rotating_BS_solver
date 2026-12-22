#!/bin/bash
# Resolution ladder for the k=0 fundamental of compact solitonic m=2 stars (past the light ring).
# One star per job: sbatch --export=BG=sm2_w0.15,T=0.016 ladder.slurm ; results in out/
# Clean (resolved) modes have gauge violation gv ~1e-6; here gv is 5e-3..4e-2 at N_s<=200, N_th<=16.
cd "$(dirname "$0")"; mkdir -p out
for g in "200 16" "300 16" "400 16" "200 24" "300 24" "300 32" "400 32"; do
  set -- $g
  for D in 0 1; do
    KAZ=0 PF=1 DAMP=$D GSRC=0 ORD=6 RMAX=30 BSTR=3 NEV=12 MAXIT=200 \
      python ../../eig_spec.py bg/$BG/bs2d.dat $1 $2 "$T+0j" > out/${BG}_s$1_n$2_d$D.txt 2>&1
  done
done

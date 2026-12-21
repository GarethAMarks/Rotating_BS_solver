# Cross-thread audit of the oscillation-mode data (2026-12-20)

- `lane.sh jobs.txt`: runs `eig_spec.py` jobs sequentially; job lines are
  `name | ENV=... | background dir | Ns | Nth | targets`. Work dir /home/user/aud (bg/<tag>/bs2d.dat, out/, logs/).
  Raw outputs are copied to project files quasi_radial_modes/data/audit_1220/raw/.
- `laneA-O.txt`: the job lists used, in order (Proca m=1 compact end, Proca m=2 k=0 and bar, Dirac compact end and 6th-order recompute, solitonic m=1). `collect_o.py` compares 6th-order Dirac k=0 values with the stored table.
- Do not chain lanes with `pgrep -f "[l]ane..."` waiters: the patterns match the other waiters and deadlock. Chain lanes inside one `bash -c`.
  Never run two 160x12+ (18 unknowns) jobs at once: the cloud box has ~15 GB and the kernel kills them.
- `sol1.par` + `watch.sh`: solitonic (sigma=0.05) m=1 arclength chain through omega_min, with a watcher that
  snapshots every bs2d.dat the solver writes (accepted models only); backgrounds in project files
  quasi_radial_modes/data/audit_1220/backgrounds/solitonic_m1/.

# Rotating and dipolar boson star families: bundle

One `*_families2d.dat` per family, plus the `.par` file(s) of the run(s) it came from
(named `<family>.<original run name>.par`). Assembled 2026-11-30 from existing runs in the
shared folder; no new computations. Original files were copied, not moved or edited.

## File format

Same as the solver's `families2d.dat`: the first `#` line is the solver header, the second
`#` line is a bundle note, the third gives the column names. Columns 1-15 are always

`kappa omega phi_max mass_komar mass_asym charge angmom angmom_asym residual_inf newton_iters J_over_M2 R99_K R99_Q C_K C_Q`

Some runs add `light_rings ergo_gtt_max` (newer solver) and/or `lorenz` (Proca). kappa = 8 pi
(gravitating) throughout. Dirac files report m_azimuthal = 2m (so m=1/2 shows as m=1, m=3/2 as m=3)
and J < 0 by the solver's sign convention.

Where a family was combined from several runs, the segments are concatenated in order along
the family and separated by `# --- segment: ... ---` comment lines, naming the source run.
`numpy.loadtxt` skips these, so each file loads as one array; split on the comments if you need
the segments separately. Two-leg families (an "upper" leg from the seed towards omega -> 1 and a
"lower" leg towards the core of the family) are stored as: upper leg reversed (omega -> 1 first,
down to the seed), then the lower leg starting at the seed, so the file runs continuously along the curve.

## Families and choices

| Folder / file | Source run(s) | Grid (Nr x Ntheta) | omega range | Notes |
|---|---|---|---|---|
| mini/mini_m1 | boson_star_dipolar/data/rm1even_up + rm1even | 250x31 | 0.998 -> 0.646 | Both legs. These were the even-parity m=1 control runs from the dipolar work (scalar_parity = +1); no dedicated m=1 mini family run is stored elsewhere. M_max 1.3154. |
| mini/mini_m2 | boson_star_high_m/data/m2_600L | 600x31 | 0.90 -> 0.512 | Chosen over m2_400 (finer grid, L floor 0.03). Lower leg only (no run above omega = 0.9). |
| mini/mini_m3 | m3_log600 + m3_log600_deep_restart | 600x31 | 0.95 -> 0.4192 | Deep-end restart appended (same grid; first restart row, which duplicated the end point, dropped). Restart had 2 extra columns, trimmed to the common 15. |
| mini/mini_m4 | m4_log400 | 400x31 | 0.95 -> 0.3814 | Log band run; reaches deeper than m4_400L. |
| mini/mini_m5 | high_m/hm_m5_t61 | 400x61 | 0.95 -> 0.3601 | Ntheta 61 preferred over m5_400L (Ntheta 31 is too coarse for m >= 5). |
| mini/mini_m6 | high_m/hm_m6_400t91 | 400x91 | 0.95 -> 0.3461 | Finest angular grid. hm_m6_400t61 (not bundled) agrees and reaches omega 0.3460. |
| mini/mini_m7 | high_m/hm_m7_t61b | 400x61 | 0.94 -> 0.3356 | |
| mini/mini_m8 | high_m/hm_m8_t81 + hm_m8_t81_r | 400x81 | 0.736 -> 0.3279 | Bootstrapped from m=7 at omega 0.736, so nothing above 0.736 exists. Same-grid deep restart appended. |
| quartic_lambda100/quartic_m1..m7 | quartic_solitonic/data/q1..q7 | 400x31 | from 0.90 (m=1) / 0.95 | Single runs. |
| quartic_lambda100/quartic_m8 | q8_N400_T71 | 400x71 | 0.95 -> 0.3477 | Ntheta 31 gives a spurious J/M^2 > 1 at m=8; T71 is the finest/longest run. |
| solitonic_sigma0.05/solitonic_m1, m2 | s1, s2 | 400x31 | 0.90 -> spiral | |
| solitonic_sigma0.05/solitonic_m3 | s3b | 600x41 | 0.70 -> 0.166 (through M_max, omega_min 0.116) | Complete family through M_max into the unstable branch. s3d (600x61) stops near M_max and is not bundled. |
| solitonic_sigma0.05/solitonic_m4 | s4 (omega > 0.1935) + s4d | 600x41, then 600x61 | 0.70 -> 0.106 | **Grid change at the seam:** M jumps by -0.47% and J/M^2 by +0.008 at omega = 0.1935. Treat the 600x41 part as lower accuracy. |
| solitonic_sigma0.05/solitonic_m5 | s5 (omega > 0.1559) + s5b + s5f | 600x61, then 600x81 | 0.6575 -> 0.0959 | Highest m constructed for sigma = 0.05. Seam at omega = 0.1559: M +0.07%, J/M^2 -0.003. Family still open (M rising, J/M^2 ~ 1.0009 and falling at the end). s5c/d/e were partial retries inside the s5b range and are not bundled. Nothing above omega 0.6575 was kept. |
| mini_dipolar/dipolar_mini_m1 | boson_star_dipolar/data/rmini1_up + high_m/data/dipolar/dp1 | 300x41 upper, 400x41 lower | 0.998 -> 0.885 (omega_min 0.684) | Spinning dipole, scalar_parity = -1. Seed points of the two grids agree to 1e-7 in M. |
| mini_dipolar/dipolar_mini_m2 | high_m/data/dipolar/dp2 | 400x41 | 0.95 -> 0.626 -> backbends to 1.004 | Lower leg only; no upper-leg run exists. |
| proca/proca_m1 | high_m/data/proca_dirac/pm1 | 400x31 | 0.90 -> 0.466 | Fundamental m=1 Proca star. Lower leg only. |
| proca/dipolar_proca_m1 | boson_star_dipolar/data/prd1_up + prd1_dn | 300x41 | 0.995 -> 0.849 (omega_min 0.661) | Spinning dipole, proca_parity = -1. Both legs. |
| dirac/dirac_m1half | high_m/data/proca_dirac/dirac | 400x31 | 0.90 -> 0.828 (spiral, omega_min 0.680) | Ground state. dirac600 agrees (3e-6) but has fewer points. Lower leg only. |
| dirac/dipolar_dirac_m1half | boson_star_dipolar/data/dird_up + dird_dn240 | 160x21 upper, 240x31 lower | 0.9975 -> 0.892 (omega_min 0.726) | m=1/2 dipole (dirac_parity = +1, dirac_seed_cos = 1). Seed Komar mass differs by 6e-4 between the two grids. The asymptotic mass is unreliable near M_max; use mass_komar. |
| dirac/dipolar_dirac_m3half | boson_star_dipolar/data/dm32d_up + dm32d_dn | 240x31 | 0.997 -> 0.752 -> back to 1.0 | Spinning dipole m=3/2 (parity +1, seed_cos). Backbends towards omega -> 1. |

## Not found / gaps

- No stored run covers the low-mass (upper, omega -> 1) leg for mini m=2..8, quartic m=1..8,
  solitonic m=1..5, dipolar mini m=2, Proca m=1 or Dirac m=1/2. Those families start at the seed
  frequency shown above (0.9-0.95, or 0.736 for mini m=8).
- Not bundled but available in the shared folder: mini m=9 (high_m/hm_m9_t101_full), Proca m=2..8
  (proca_dirac/pm2..pm8), dipolar mini m=3..8 (data/dipolar/dp3..dp8), non-spinning m=0 dipoles
  (boson_star_dipolar/data/dmini2, dsol4/5, prd_*, prdip_*), and the m=3/2 Dirac ground state (dm32g_*).

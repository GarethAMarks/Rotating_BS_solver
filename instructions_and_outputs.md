# Rotating boson stars as initial data: instructions and outputs

How to build one rotating scalar boson star, alone or with a real scalar field ("RSF") ring around it,
read the files the solver writes, and set up a collapse bisection in the ring amplitude. Derivations,
all parameters and accuracy tests are in the [README](README.md); families of stars are covered in the
[usage guide](docs/usage_guide.md).

Units: $c=1$, $G=\kappa/8\pi$ ($G=1$ for $\kappa=8\pi$), boson mass $\mu=1$. The rotation axis is $z$.

## 1. Build and run

```bash
make                                          # C++17 compiler only; gives ./rotating_bs_solver
mkdir -p runs/star && cd runs/star            # output goes to the current directory: one directory per run
../../rotating_bs_solver star.par > log
```

A parameter file has one `name = value` per line, with spaces around `=`. **Misspelled names are
ignored without a message.** The exit code is 0 on success; the log then ends with
`[ok] Rotating solve completed.`

## 2. One star, no ring

`star.par`, a mini boson star with $m=1$ chosen by its maximum amplitude $\max|\Phi|$ (about 1 min):

```
sequence_mode = rotating
matter = scalar
potential = mini
m_azimuthal = 1
kappa_target = 25.132741228718345
Nr = 400
Ntheta = 41
radial_grid = adaptive
omega_target = 0.9
rot_seed_amp = 0.02
rot_seed_width = 6
continuation_mode = arclength
delta_omega = 0.01
single_model_phi_max = 0.03
output_cartesian_values = 1
```

The solver converges a first star at `omega_target` from the analytic seed (`rot_seed_*`), follows the
family toward lower $\omega$ (`delta_omega > 0`), and stops on the star with the requested amplitude.
This one has $\omega=0.8249$, $M=1.2867$, $J=Q=1.3459$.

- **Choose by frequency instead:** set `omega_target` to the value wanted, `continuation_mode = omega`,
  `delta_omega = 0`, and drop `single_model_phi_max`. This works where the seed converges, roughly
  $0.8<\omega<0.98$ for mini stars.
- **Other stars:** `potential` and its couplings are in the README's
  [potentials table](README.md#units-and-conventions); seeds for $m=3$ and above are in
  `examples/rotating_mini_m3.par`.
- **Check:** `mass_komar` against `mass_asym` in `families2d.dat`, and the constraints with
  `python3 tools/check_cartesian_constraints.py runs/star/bs3d_cartesian.dat` (needs numpy).

## 3. The same star with a ring

`ring.par`, run in its own directory (about 15 s). It restarts from the star of section 2, so only the
ring is new:

```
sequence_mode = rotating
matter = scalar
potential = mini
m_azimuthal = 1
kappa_target = 25.132741228718345
Nr = 400
Ntheta = 41
radial_grid = adaptive
init_file = /full/path/to/runs/star/bs2d.dat
continuation_mode = omega
delta_omega = 0
output_cartesian_values = 1
rsf_ring = 1
rsf_amplitude = 0.01
rsf_r0 = 30
rsf_width = 4
rsf_ring_power = 2
```

The ring is a massless real scalar field, axisymmetric and momentarily at rest, so about half of it
falls in and half leaves:

$$\psi_R=a\Big(\frac{\rho}{r_0}\Big)^{2p}\Big[e^{-(r-r_0)^2/w^2}+e^{-(r+r_0)^2/w^2}\Big],\qquad \rho^2=x^2+y^2,$$

with $a$ = `rsf_amplitude`, $r_0$ = `rsf_r0`, $w$ = `rsf_width`, $p$ = `rsf_ring_power` ($p=0$: a spherical
shell). The Hamiltonian and momentum constraints are solved again for star plus ring. By default the
star keeps its $Q$, $J$ and proper geometry.

- **`init_file`:** keep the physics parameters (`potential`, its couplings, `m_azimuthal`,
  `kappa_target`) equal to the star's. If the path is wrong the solver only warns and starts from the
  default seed, so look for `[info] initial state from ...` in the log.
- **Ring position:** start it outside the star, with $r_0-2w$ beyond `R99_Q` (`families2d.dat`).
- **Resolution:** the radial points cluster on the star, so check that the spacing at $r_0$ resolves $w$.
  Here it is about $w/4$; `Nr = 800` lowers the Hamiltonian constraint norm from $4\times10^{-7}$ to
  $3\times10^{-8}$.
- **Masses:** the log line `ADM mass:` gives the star, star plus ring, and the ring alone.

## 4. Output files

| file | written | content |
|---|---|---|
| **`bs3d_cartesian.dat`** | `output_cartesian_values = 1` | **the initial data**: 3+1 variables in Cartesian components, with the ring if there is one |
| `bs3d_cartesian_background.dat` | with a ring | the star alone, same format |
| `rsf_ring.dat` | with a ring | `r theta psi_over_psi_inf v psi_rsf`: solution of the constraint solve (not needed to evolve) |
| `bs2d.dat` | always | the star on the solver's grid: `i j r theta f l g W phi`, $0\le\theta\le\pi/2$; header line 1 has $\kappa$ and $\omega$; used by `init_file` |
| `families2d.dat` | always | one line per star solved, the last one being the final star: `kappa omega phi_max mass_komar mass_asym charge angmom ...` (names in the header; star only, no ring) |

Only the last line of `families2d.dat` belongs to the model in the other files. `bs2d.dat` is
always the star alone, in its own coordinates.

### `bs3d_cartesian.dat`

Text. Lines starting with `#` repeat the conventions; the last of them lists the columns (numbered from 0):

| columns | names | meaning |
|---|---|---|
| 0–2 | `r theta varphi` | spherical coordinates of the point |
| 3–5 | `x y z` | the same point in Cartesian coordinates |
| 6 | `alpha` | lapse |
| 7–9 | `beta_x beta_y beta_z` | shift $\beta^i$ (upper index) |
| 10–15 | `gxx gxy gxz gyy gyz gzz` | physical spatial metric $\gamma_{ij}$ (not conformally rescaled) |
| 16–21 | `Kxx Kxy Kxz Kyy Kyz Kzz` | extrinsic curvature $K_{ij}$; its trace is 0 |
| 22–25 | `Phi_re Phi_im Pi_re Pi_im` | complex scalar $\Phi$ and $\Pi$ |
| 26–29 | `rho Sx Sy Sz` | energy density and $S_i$ of all matter, ring included |
| 30–31 | `psi_rsf Pi_rsf` | **ring runs only:** the real scalar $\psi_R$ and its $\Pi_R$ (zero) |

Without a ring there are 30 columns (32 with `curvature_scalars = 1`, which appends
`R_scalar Kretschmann`; for ring runs these go to the background file only). Read columns by name.

**Grid.** Rows run over $r$, then $\theta$ (faster). There are `Nr - 1` radii, starting at $r=0$ and
non-uniform (the point at infinity is left out; the last radius here is about 1200), and
`2 Ntheta - 1` uniform angles on $0\le\theta\le\pi$. All points lie in the half-plane $\varphi=0$
($y=0$, $x\ge0$). For another azimuth, with $R$ the rotation by $\varphi$ about $z$:

- $\beta^i,S_i\to Rv$; $\gamma_{ij},K_{ij}\to RTR^{\mathsf T}$;
- $(\Phi,\Pi)\to e^{im\varphi}(\Phi,\Pi)$;
- $\alpha,\rho,\psi_R,\Pi_R$ unchanged.

`full_cartesian_grid = 1` writes `cartesian_nphi` azimuths instead ($\varphi$ fastest).

**Conventions.**

- $ds^2=-\alpha^2dt^2+\gamma_{ij}(dx^i+\beta^idt)(dx^j+\beta^jdt)$ and
  $K_{ij}=-\frac1{2\alpha}(\partial_t\gamma_{ij}-D_i\beta_j-D_j\beta_i)$.
- Star: action $-\partial\bar\Phi\,\partial\Phi-U(|\Phi|)$, $U=\mu^2|\Phi|^2$ for mini stars,
  $\Phi=\phi(r,\theta)\,e^{i(\omega t+m\varphi)}$. Ring: action $-\frac12(\partial\psi_R)^2$.
- $\Pi=n^a\partial_a\Phi=(\partial_t\Phi-\beta^i\partial_i\Phi)/\alpha$, and the same for $\Pi_R$.
- Constraints: $R+K^2-K_{ij}K^{ij}=2\kappa\rho$, $D_j(K^j{}_i-\delta^j_iK)=\kappa S_i$.

**What usually goes wrong on import.**

- *Scalar normalisation.* A code with action $-\frac12(\partial\phi_1)^2-\frac12(\partial\phi_2)^2$ needs
  $\phi_1+i\phi_2=\sqrt2\,\Phi$, and the same factor on $\Pi$. The ring needs no factor.
- *Sign of $\Pi$.* Flip $\Pi$ if the code defines it as $-n^a\partial_a\Phi$.
- *Sense of rotation.* The angular momentum points along $-z$: $J_z=-$`angmom`.
- *Coordinates with a ring.* They are the star's multiplied by $s=\psi_\infty^2$ (in the header;
  0.997 above). The file is consistent as it stands: use it directly, but do not mix it with $r$
  from `bs2d.dat`.
- *Gauge with a ring.* $\alpha$ and $\beta^i$ are still the star's. They are a free choice.

**Reading it** (tested against `full_cartesian_grid = 1` output; needs numpy and scipy):

```python
import re
import numpy as np
from scipy.interpolate import RectBivariateSpline

class BSData:
    """bs3d_cartesian.dat (varphi = 0 half-plane) -> fields at any Cartesian points, t = 0."""
    def __init__(self, path="bs3d_cartesian.dat"):
        head = [l for l in open(path) if l.startswith("#")]
        self.names = head[-1][1:].split()                      # last header line: the column labels
        self.m = float(re.search(r" m = (\S+);", "".join(head)).group(1))
        d = np.loadtxt(path)
        nt = len(np.unique(d[:, 1]))
        d = d.reshape(-1, nt, d.shape[1])                      # [i_r, j_theta, column]
        self.r, self.th = d[:, 0, 0], d[0, :, 1]
        self.f = {n: RectBivariateSpline(self.r, self.th, d[:, :, k], s=0)
                  for k, n in enumerate(self.names) if k > 5}

    def __call__(self, x, y, z):
        r, th, ph = np.sqrt(x*x + y*y + z*z), np.arctan2(np.hypot(x, y), z), np.arctan2(y, x)
        u = {n: s.ev(r, th) for n, s in self.f.items()}
        c, s, o = np.cos(ph), np.sin(ph), 0*ph
        R = np.array([[c, -s, o], [s, c, o], [o, o, o + 1]])
        for a in ("beta_", "S"):                               # vectors: R v
            v = np.array([u[a + i] for i in "xyz"])
            u.update(zip([a + i for i in "xyz"], np.einsum("ij...,j...->i...", R, v)))
        for a in ("g", "K"):                                   # tensors: R T R^T
            T = np.array([[u[a + min(i, j) + max(i, j)] for j in "xyz"] for i in "xyz"])
            T = np.einsum("ik...,kl...,jl...->ij...", R, T, R)
            u.update({a + "xyz"[i] + "xyz"[j]: T[i, j] for i in range(3) for j in range(i, 3)})
        for a in ("Phi", "Pi"):                                # complex scalar: e^{i m varphi}
            w = (u[a + "_re"] + 1j*u[a + "_im"]) * np.exp(1j*self.m*ph)
            u[a + "_re"], u[a + "_im"] = w.real, w.imag
        return u                                               # alpha, rho, psi_rsf, Pi_rsf: unchanged

```

`BSData()(x, y, z)["gxx"]` and so on. **First test of a new import:** evolve the star without a ring. The
geometry should stay constant and $\Phi$ should rotate as $e^{i\omega t}$, with $\omega$ from `bs2d.dat`.

## 5. Bisection around collapse

The control parameter is `rsf_amplitude`; the star and the ring's shape stay fixed. A weak ring leaves a
perturbed star, a strong one makes a black hole.

1. **Choose a star that is stable on its own.** In an axisymmetric evolution that means before the first
   maximum of $M$ along the family. Beyond it, truncation error alone can start the collapse. In full
   3D, rotating scalar stars can also have non-axisymmetric instabilities, so evolve the star without a
   ring first, for as long as the longest run planned.
2. **Build it once** (section 2) and use its `bs2d.dat` as `init_file` everywhere, by absolute path.
   Every amplitude then perturbs the same star, and each data set takes seconds.
3. **Fix the ring's shape and `Nr`**, and keep them for the whole bisection. Add
   `rsf_isolated_reference = 0` to skip the extra solve for the ring's own mass (the log then
   reports `ring alone 0`).
4. **Bracket the threshold** with a coarse scan. The ring's mass grows roughly as $a^2$ while it is small
   (for the ring above, 0.094 at $a=0.01$ and 0.376 at 0.02, next to a star of 1.287). Keep it well below
   $r_0/2$, otherwise the ring itself is close to collapse; for very large $a$ the constraint solve fails
   and the exit code is 1.
5. **Bisect:**

```bash
#!/bin/bash
# usage: ./bisect.sh A_LOW A_HIGH N      A_LOW disperses, A_HIGH collapses (check both first)
solver=/path/to/rotating_bs_solver
lo=$1; hi=$2
for n in $(seq "$3"); do
  a=$(python3 -c "print(repr(($lo + $hi)/2))")
  mkdir "a_$a" || exit 1                                        # always a new, empty directory
  sed "s/^rsf_amplitude = .*/rsf_amplitude = $a/" ring.par > "a_$a/ring.par"
  (cd "a_$a" && $solver ring.par > log) || { echo "solver failed at $a"; exit 1; }
  verdict=$(cd "a_$a" && ../evolve.sh)                          # yours: prints collapsed | dispersed
  case $verdict in
    collapsed) hi=$a ;;
    dispersed) lo=$a ;;
    *) echo "undecided at $a: evolve for longer"; exit 1 ;;
  esac
  echo "$n $a $verdict [$lo, $hi]" | tee -a bisect.log
done
```

`ring.par` is the file of section 3, with an absolute `init_file`. `evolve.sh` stands for your own code:
it is called in the directory holding `bs3d_cartesian.dat` and must print the verdict and nothing else.

**Deciding the verdict.**

- *Collapsed:* an apparent horizon is found. A threshold on the lapse or conformal factor alone can
  misjudge runs close to the threshold, which may linger and then expand again.
- *Dispersed:* not at the first bounce. The star is usually still bound and falls back, so wait until a
  later contraction has also turned round, at a higher minimum lapse than the one before.
- *Undecided:* evolve for longer; do not assign it to either side.

**Practical points.**

- The ring arrives after $t\approx r_0$, and the decision takes longer the closer $a$ is to the threshold.
- The outgoing half of the ring reaches the outer boundary: put it far enough away, or make it absorbing.
- Monitor the scalar charge $Q$ and $J$. In axisymmetry both are conserved until matter is lost through a
  boundary or a horizon, so a drift before that is numerical error.
- The threshold amplitude depends on the evolution's resolution. Repeat the last steps of the bisection
  at a second resolution before quoting digits.

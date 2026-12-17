# Linear perturbations: the analogue of the radial modes for rotating stars

## Which modes play the role of the radial modes?

A spherical boson star, $\Phi=\phi(r)e^{i\omega t}$, has radial ($\ell=0$) oscillation modes. The
fundamental one has $\sigma^2>0$ on the stable branch and passes through $\sigma^2=0$ at the mass
maximum, where the stable branch ends (the turning-point theorem).

A rotating star, $\Phi=\phi(r,\theta)e^{i(\omega t+m\varphi)}$ on a stationary, axisymmetric metric,
is not invariant under $\partial_t$ or $\partial_\varphi$ alone. It is invariant under
$\partial_t-\omega\,\mathcal Q$ and $\partial_\varphi-m\,\mathcal Q$, where $\mathcal Q$ is the
$U(1)$ phase rotation. Linear perturbations therefore separate into sectors labelled by a frequency
$\sigma$ and an integer $k$, the azimuthal number *relative to the background*:

$$\delta\Phi=e^{i(\omega t+m\varphi)}\big[u(r,\theta)\,e^{i(k\varphi-\sigma t)}+v^*(r,\theta)\,e^{-i(k\varphi-\sigma^* t)}\big],\qquad
\delta g_{\mu\nu}\propto e^{i(k\varphi-\sigma t)} .$$

The field perturbation couples the azimuthal numbers $m+k$ and $m-k$, and the metric perturbation
has azimuthal number $k$.

* **$k=0$ is the analogue of the radial sector.** These perturbations keep the background's
  symmetry ansatz: the field keeps its $e^{im\varphi}$ dependence and the metric stays
  axisymmetric. In the limit $m=0$ this sector contains the spherical radial modes. They are
  **not radial** in a rotating star. Rotation couples $\ell=0$ to $\ell=2,4,\dots$, and the mode
  moves the field across its whole $(r,\theta)$ profile, so the literature on rotating fluid stars
  calls them *quasi-radial* modes (Font, Stergioulas & Kokkotas 2000; Dimmelmeier et al. 2006).
  The metric perturbation is generically not circular: $h_{tr}$, $h_{r\varphi}$ and similar
  components are switched on. So the stationary solver's Lewis–Papapetrou ansatz cannot describe
  these modes, but the 2DChombo twist cartoon can. The cartoon evolves exactly this sector:
  every field has $L_\varphi\Phi=im\Phi$ and the metric is axisymmetric with twist.
* **Turning points.** Moving along the family is a zero-frequency $k=0$ deformation. At the mass
  (and charge) maximum, the fundamental quasi-radial mode has $\sigma^2\to0$, exactly as in the
  spherical case. The equatorially even sector holds the fundamental mode.
* **$k\neq0$** are non-axisymmetric modes ($k=2$ bar, $k=1$, ...). They hold the non-axisymmetric
  instability of $m=1$ mini stars (Sanchis-Gual et al. 2019; Di Giovanni et al. 2020; Siemonsen &
  East 2021). They are not the analogue of radial modes and need a 3D code.

## Tools

### `tools/radial_modes.py`: spherical stars, linear perturbation theory

Fully constrained formulation in polar-areal gauge, with the solver's normalisation
($\mathcal L=-|\partial\Phi|^2-U(|\Phi|^2)$, $\kappa=8\pi$). It works in the frame co-rotating with
the background phase, where the star is a fixed point. The linearisation is built by central
differences of the discrete right-hand side, and its eigenvalues $\lambda=\pm i\sigma$ give the
radial modes. Potentials: mini, repulsive (quartic) and solitonic, as in `potentials.cpp`.
The discretisation is second order; combine $h$ and $h/2$ by Richardson extrapolation.

```python
import radial_modes as rm
pb = rm.RadialProblem(rm.Potential("mini"), R=40, N=400)
bg = pb.background(0.05)      # central |Phi| (solver phi_max); returns omega, M, Q
print(pb.modes(3))            # sigma^2 of the lowest three radial modes
```

Checks: mini family $M_{\max}=0.6330$ at $\phi_c=0.054$, $\omega=0.853$, where $\sigma_0^2$
changes sign. At $\omega=0.90$ the solver gives $\phi_{\max}=0.03346$ and $M=0.6046$, against
$0.03347$ and $0.6045$ here.

### `tools/pair_modes.py`: rotating stars, from 2DChombo $\pm$ pairs

Start two twist-cartoon evolutions from the same solver model, with `phi_amplitude_factor` set to
$1\pm\epsilon$ (here $\epsilon=0.005$). Half the difference of their diagnostics is the linear
response to a $k=0$, equatorially even perturbation. The even orders in $\epsilon$ cancel, and so
does the truncation drift of the unperturbed star. `pair_modes.py` fits damped sinusoids to
$\max|\phi|$, $\min\chi$ and $\min\alpha$:

```bash
python3 tools/pair_modes.py run_plus run_minus 50 2
```

This is the method used for quasi-radial modes of rotating relativistic fluid stars (time
evolution, then a Fourier or fit analysis). It is validated below against the spherical
eigenvalue code.

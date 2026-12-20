"""Mark statements in quasi_radial_modes.tex that later fixes made out of date (20 Dec audit).
usage: patch_1220.py IN OUT ; every replacement must match exactly once."""
import sys
s = open(sys.argv[1]).read()
U = r'\emph{Update (20 Dec.):} '
R = []  # (old, new)

R.append((r"\date{Last updated: 19 December 2026}", r"\date{Last updated: 20 December 2026}"))
R.append((r"""holds the current numbers; entries marked ``pending'' are still being computed.""",
r"""holds the current numbers; entries marked ``pending'' are still being computed.

\noindent\textbf{Corrections of 20 December.} Later fixes changed some earlier statements: sixth-order radial
stencils and harder core clustering for compact stars, the Lorenz cure for Proca stars, the phase fix restricted
to $k=0$, and a bug in \texttt{eig\_spec.py} that treated every scalar background as mini. Each affected
statement is marked in place with ``Update (20 Dec.)''; details are in Secs.~\ref{sec:audit} and \ref{sec:diagnosis}.
Solitonic results are being regenerated.""" ))

# Proca m=1 k=0 compact end
R.append((r"""background the $\omega=0.70$ mode has $\mathrm{Im}\,\chi=-2.5\times10^{-4}$, and the whole spectrum
near $\omega=0.65$ is cluttered; on $400\times61$ it is clean.""",
r"""background the $\omega=0.70$ mode has $\mathrm{Im}\,\chi=-2.5\times10^{-4}$, and the whole spectrum
near $\omega=0.65$ is cluttered; on $400\times61$ it is clean.
""" + U + r"""$\omega=0.70$ is $0.05624$ (Richardson, Sec.~\ref{sec:resolution}). $\omega=0.65$ is real,
$\chi=0.04853$. With sixth-order stencils, core clustering $b=3.5$ and the Lorenz cure the compact end is resolved
down to $\omega=0.58$: $0.04085$ ($0.62$), $0.03437$ ($0.60$), $0.02734$ ($0.58$), $0.0247$ ($0.57$, indicative)
(Sec.~\ref{sec:diagnosis}). The difficulty was mostly the mode grid's radial resolution of the core, not the
background. $\chi^2\to0$ at $M_{\max}$ ($\omega=0.551$) is still unchecked."""))

R.append((r"""\emph{Open problem: azimuthal number $\ge2$.} When""",
r"""\emph{Open problem: azimuthal number $\ge2$} (superseded: solved by the axis-regular spectral basis below,
which gives the Proca bar sector and the $m\ge2$ families). When"""))

# Proca families m=2
R.append((r"""setting-independent but not yet resolution-converged. $M\,\mathrm{Im}\,\chi=0.042, 0.068, 0.074$.""",
r"""setting-independent but not yet resolution-converged. $M\,\mathrm{Im}\,\chi=0.042, 0.068, 0.074$.
  """ + U + r"""at $\omega=0.50$ the bar branch is $-0.3076+0.0337i$ (Sec.~\ref{sec:audit})."""))
R.append((r"""a non-oscillatory axisymmetric instability, but it was seen at one star only and needs tracing along the family.""",
r"""a non-oscillatory axisymmetric instability, but it was seen at one star only and needs tracing along the family.
  """ + U + r"""spurious: it is absent with the Lorenz cure (Sec.~\ref{sec:audit}). The $m=2$ family has no
  $k=0$ instability."""))
R.append((r"""$N_\theta$-converged but move by $4\times10^{-3}$ under damping $0.3$: still unresolved.""",
r"""$N_\theta$-converged but move by $4\times10^{-3}$ under damping $0.3$: still unresolved
  (""" + U + r"""the bar branch is $-0.3076+0.0337i$; the stored $-0.2753+0.0096i$ was a branch switch, Sec.~\ref{sec:audit})."""))
R.append((r"""Compact stars ($\omega\lesssim0.55$ for $m\ge4$) need $N_\theta\ge20$.""",
r"""Compact stars ($\omega\lesssim0.55$ for $m\ge4$) need $N_\theta\ge20$.

""" + U + r"""\emph{Lorenz cure.} The spurious $m=0$ Proca modes of Sec.~\ref{sec:dipolar} were invariant under damping and
$\beta$, the two tests used above, so the growing modes were rechecked with the Lorenz term and Lorenz damping
($\texttt{LC}=1$, $\texttt{LD}=0.5$, $(100,12)$, $R=60$, $b=2.5$). All eleven tested survive:
$m=2$ $k=1$, $k=2$ ($0.70$); $m=3$ $k=1$ ($0.70$), $k=3$ ($0.72$); $m=4$ $k=2$ ($0.70$), $k=3$, $k=4$ ($0.72$) move by
$\le1.4\times10^{-4}$; $m=5$ $k=1$--$4$ ($0.70$--$0.72$) by $10^{-5}$--$8\times10^{-4}$, within the $N_\theta=12$ error for $m=5$.
Raw: \texttt{data/proca/raw/lorenz\_cure\_check\_1220/}."""))

# Solitonic campaign k=2
R.append((r"""  Growth rates are therefore at most $\sim0.016\mu$, against $0.02$--$0.04$ for the mini and quartic bar modes.""",
r"""  Growth rates are therefore at most $\sim0.016\mu$, against $0.02$--$0.04$ for the mini and quartic bar modes.
  """ + U + r"""\textbf{superseded.} The campaign searched with $\mathrm{Im}\,\chi=0.005$ targets and missed a strong $k=2$
  band on the diffuse side of $m=1$ ($\mathrm{Im}\,\chi$ from $0.003$ at $\omega=0.50$ to $0.22$ at $0.78$,
  Sec.~\ref{sec:diagnosis}); the ``isolated'' $\omega=0.5$ mode is its low end. The statements ``none for the
  less compact stars'' and the bound on growth rates do not hold, and the $m=2$--$6$ searches may share the
  same blind spot. The $k=2$ results of this campaign are being regenerated."""))

# Dirac table and compact paragraph
R.append((r"""$\tfrac12$ & .90: .03294, .86: .03794, .82: .03213, .80: .01733, .795: .00856, .79: $0.0144i$, .78: $0.0296i$ & $M_{\max}$ at .7942\\""",
r"""$\tfrac12$ & .90: .03294, .86: .03794, .82: .03213, .80: .01735, .795: .00674, .79: $0.01558i$, .78: $0.0296i$ & $M_{\max}$ at .7942\\"""))
R.append((r"""$\tfrac52$ & .75: .02723, .70: .02806, .65: .02724, .60: .02412 & no $M_{\max}$ for $\omega\ge0.50$\\
$\tfrac72$ & .75: .02233, .70: .02367, .65: .02393, .60: .02211 & no $M_{\max}$ for $\omega\ge0.50$\\
$\tfrac92$ & .75: .01870, .70: .02003, .65: .02055, .60: .01981 & no $M_{\max}$ for $\omega\ge0.50$\\""",
r"""$\tfrac52$ & .75: .02723, .70: .02806, .65: .02724, .60: .02521, .55: .02117, .50: .01508 & no $M_{\max}$ for $\omega\ge0.50$\\
$\tfrac72$ & .75: .02233, .70: .02367, .65: .02393, .60: .02301, .55: .02071, .50: .01658 & no $M_{\max}$ for $\omega\ge0.50$\\
$\tfrac92$ & .75: .01870, .70: .02003, .65: .02055, .60: .01981, .55: .01814 & no $M_{\max}$ for $\omega\ge0.50$\\"""))
R.append((r"""$m\ge3$ stars is open.""",
r"""$m\ge3$ stars is open.
""" + U + r"""the table now holds the sixth-order values of Sec.~\ref{sec:audit} for $m=\tfrac12$ near $M_{\max}$ (zero of
$\chi^2$ at $\omega=0.7942$, exactly $M_{\max}$; for $m=\tfrac32$ it moves from $0.6215$ to $\approx0.6209$) and for
$\omega\le0.60$ (the fourth-order values were low by $\sim10^{-3}$ at $0.60$; $\tfrac52$ at $0.50$ needs $b=5$, Sec.~\ref{sec:diagnosis}).
With sixth-order stencils the compact-end fundamental is clean and real, so these stars show no sign of an
oscillatory $k=0$ instability down to $\omega=0.55$ ($\tfrac72$ at $0.50$ has $\mathrm{Im}\,\chi=7\times10^{-4}$, indicative)."""))

# Resolution section
R.append((r"""$200\times31$ on. Exceptions found in other sections: compact Proca stars ($\omega\le0.70$) need
 $400\times61$, or spurious complex eigenvalues appear (sec.~\ref{sec:proca}), and thin-wall solitonic stars need
 order-6 interpolation and a small Klein--Gordon residual.""",
r"""$200\times31$ on. Exceptions found in other sections: compact Proca stars ($\omega\le0.70$) need
 $400\times61$, or spurious complex eigenvalues appear (sec.~\ref{sec:proca}), and thin-wall solitonic stars need
 order-6 interpolation and a small Klein--Gordon residual. (""" + U + r"""for compact Proca and Dirac stars the
 limiting factor turned out to be the mode grid's radial resolution of the core, not the background:
 Sec.~\ref{sec:diagnosis}.)"""))
R.append((r""" is good to $10^{-4}$. For a different $R$ or $b$, scale $N_s$ so that $h$ at the matter peak is unchanged.""",
r""" is good to $10^{-4}$. For a different $R$ or $b$, scale $N_s$ so that $h$ at the matter peak is unchanged.
 """ + U + r"""for compact stars use sixth-order radial stencils (\texttt{ORD=6}); at equal cost they remove
 $10^{-3}$ errors that fourth order leaves at $N_s=100$--$160$. If the background residual on the mode grid exceeds
 $\sim10^{-3}$, cluster the core harder ($b=3.5$ Proca, $b=5$ Dirac at $R=60$--80).
\item \emph{Proca stars:} add the Lorenz cure (\texttt{LC=1}, \texttt{LD=0.5}); essential for $m=0$ and compact
 stars, harmless otherwise (Secs.~\ref{sec:dipolar}, \ref{sec:proca_ksectors})."""))
R.append((r"""evidence against the mode. Until then, use the campaign's driver and settings for compact solitonic stars.""",
r"""evidence against the mode. Until then, use the campaign's driver and settings for compact solitonic stars.
""" + U + r"""cause found: \texttt{eig\_spec.py} did not pass the potential and treated every scalar background as mini.
Fixed; with the right potential it finds the mode (Sec.~\ref{sec:diagnosis})."""))

for old, new in R:
    n = s.count(old)
    if n != 1:
        sys.exit(f'match count {n} for: {old[:70]!r}')
    s = s.replace(old, new)
open(sys.argv[2], 'w').write(s)
print(len(R), 'replacements')

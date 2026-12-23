"""Follow one eigenmode along a family by eigenvector overlap (scalar, Proca or Dirac backgrounds).

usage: follow.py NAME K CHI0 bg1.dat bg2.dat ...      (bg1 = star at which CHI0 is a known or guessed value)
At each star the target is the quadratic/linear extrapolation of chi in omega; of the NEV eigenvalues nearest to it the one
whose eigenvector overlaps most with that of the previous star is taken. Overlap below OVMIN (default .8) is flagged 'weak',
below OVSTOP (default .4) ends the branch. A star is retried at the previous chi if the first shift gives only a weak overlap.
Output: OUTDIR/NAME.csv (one row per star) and OUTDIR/NAME_all.txt (every eigenvalue). Resumable: stars already in the csv are skipped
(the first star is then re-solved to recover the eigenvector).
env: NS NTH RMAX BSTR ORD NEV NK NK0 DAMP GSRC LC LD EQ PF OUTDIR SAVEVEC(1: npz per star) LAM SIGMA"""
import os, sys, re, time, csv
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
from rot_modes import SpectralGrid, Problem, gauge_violation
from krylov import Shifted
E = os.environ.get
RTOL = float(E('RTOL', '5e-6'))


def load(bg, G, k, matrices=True):
    """Background + operator matrices for sector k (matrices=False: background only); matter and potential from the file header."""
    hdr = open(bg).readline()
    eq = int(E('EQ', '1'))
    if 'matter=dirac' in hdr:
        from rot_modes_dirac import DiracProblem
        P = DiracProblem(bg, G, kaz=k, eq_sector=eq)
    elif 'matter=proca' in hdr:
        from rot_modes_proca import ProcaProblem
        P = ProcaProblem(bg, G, kaz=k, eq_sector=eq, lorenz_c=float(E('LC', '1')), lorenz_damp=float(E('LD', '.5')))
    else:
        pot = hdr.split('potential=')[1].split()[0]
        kw = {}
        if pot == 'solitonic':
            kw = dict(potential='solitonic', sigma_sol=float(E('SIGMA', '0.05')))
        elif pot in ('repulsive', 'quartic', 'massive'):
            kw = dict(potential='repulsive', lam=float(E('LAM', '100')))
        elif pot != 'mini':
            sys.exit('unknown potential ' + pot)
        P = Problem(bg, G, kaz=k, eq_sector=eq, **kw)
    if not matrices:
        return P, None
    P.build(reduced=True, phase_fix=(k == 0 and eq == 1 and E('PF', '1') == '1'), damp=float(E('DAMP', '0')), gsrc=float(E('GSRC', '0')))
    return P, P.matrices()


def omega_of(bg):
    return float(re.search(r' omega=([0-9.eE+-]+)', open(bg).readline()).group(1))


def normed(P, W):
    """Physical perturbation, weighted by sqrt(cell area) and normalised."""
    U = P.to_physical(W)
    G = P.G
    w = np.sqrt(G.r * G.drds(np.repeat(G.s, G.Nth)))
    U = U * np.tile(w * np.exp(-G.r / 40.0), P.nu)
    return U / np.linalg.norm(U)


def main():
    name, k, c0, bgs = sys.argv[1], int(sys.argv[2]), complex(sys.argv[3]), sys.argv[4:]
    out = E('OUTDIR', '.')
    Ns, Nth = int(E('NS', '120')), int(E('NTH', '12'))
    R, b = float(E('RMAX', '60')), float(E('BSTR', '3'))
    G = SpectralGrid(Ns=Ns, Nth=Nth, R=R, b=b, order=int(E('ORD', '6')))
    nev = int(E('NEV', '12'))
    nk, nk0 = int(E('NK', '30')), int(E('NK0', '60'))  # Krylov sizes: with the previous eigenvector / first star
    ovmin, ovstop = float(E('OVMIN', '.8')), float(E('OVSTOP', '.4'))
    DW = float(E('DISTW', '1'))
    fn = '%s/%s.csv' % (out, name)
    done = {}
    if os.path.exists(fn):
        for r in csv.DictReader(open(fn)):
            done[r['omega']] = complex(float(r['chi_re']), float(r['chi_im']))
    new = not os.path.exists(fn) or os.path.getsize(fn) == 0
    f = open(fn, 'a')
    if new:
        f.write('omega,k,chi_re,chi_im,gauge_viol,overlap,flag,Ns,Nth,R,b,order,damp,gsrc,background\n')
    fa = open('%s/%s_all.txt' % (out, name), 'a')
    hist, vprev, Wprev = [], None, None
    for i, bg in enumerate(bgs):
        w = omega_of(bg)
        key = '%.6f' % w
        nxt = '%.6f' % omega_of(bgs[i + 1]) if i + 1 < len(bgs) else None
        if key in done and nxt in done:
            hist.append((w, done[key]))
            continue
        t0 = time.time()
        P, (A0, A1, A2) = load(bg, G, k)
        if key in done:
            pred = done[key]
        elif not hist:
            pred = c0
        elif len(hist) == 1:
            pred = hist[-1][1]
        elif len(hist) == 2 or abs(hist[-1][0] - hist[-3][0]) < 1e-9:
            (w1, c1), (w2, c2) = hist[-2:]
            pred = c2 + (c2 - c1) * (w - w2) / (w2 - w1)
        else:
            ws = np.array([x for x, _ in hist[-3:]]); cs = np.array([c for _, c in hist[-3:]])
            pred = sum(cs[a] * np.prod([(w - ws[q]) / (ws[a] - ws[q]) for q in range(3) if q != a]) for a in range(3))
        # Up to 6 factorisations: loose Ritz pairs choose the next shift until the best-overlap pair is converged.
        best, s0, W0, c0_ = None, pred + 5e-4j, Wprev, (hist[-1][1] if hist else None)
        for it in range(6):
            S = Shifted(A0, A1, A2, s0)
            cand = []
            for s, W, res in S.pairs(W0, c0_, nk=nk if W0 is not None else nk0, loose=True)[:nev]:
                v = normed(P, W)
                cand.append((abs(np.vdot(vprev, v)) if vprev is not None else np.exp(-abs(s - pred) / 1e-2), s, W, res, v))
            del S
            if not cand:
                nk0 = int(1.5 * nk0)
                continue
            for ov, s, W, res, v in cand:
                if res < RTOL:
                    gv = gauge_violation(P, P.to_physical(W), s, rmax=30)
                    fa.write('%s k%d w %s target %.5f%+.5fi chi %+.6f %+.6fi gv %.1e res %.0e ov %.4f\n' % (name, k, key, s0.real, s0.imag, s.real, s.imag, gv, res, ov if vprev is not None else np.nan))
            fa.flush()
            # metric-dominated eigenvectors of neighbouring modes overlap by >.9 with each other near compact stars, so the
            # distance to the predicted chi breaks near-ties
            c = max(cand, key=lambda x: x[0] - (DW if len(hist) > 1 else 0.1 * DW) * abs(x[1] - pred))
            stalled = it >= 1 and c[3] < 3e-3 and abs(c[1] - cprev) < 1e-6  # residual floor of the factorisation, chi converged
            cprev = c[1]
            if c[3] < RTOL or stalled:
                best = (c[0], c[1], c[4], gauge_violation(P, P.to_physical(c[2]), c[1], rmax=30), c[0] if vprev is not None else np.nan, c[2])
                break
            fa.write('%s k%d w %s it %d best-overlap Ritz %.6f%+.6fi res %.0e ov %.3f\n' % (name, k, key, it, c[1].real, c[1].imag, c[3], c[0]))
            s0, W0, c0_ = c[1] + 5e-4j, c[2], c[1]
        if best is None:
            print(name, key, 'no eigenvalue converged', flush=True)
            break
        _, s, v, gv, ov, W = best
        if vprev is not None and ov < ovstop:
            print(name, key, 'branch lost: best overlap %.2f chi %.5f%+.5fi' % (ov, s.real, s.imag), flush=True)
            break
        flag = 'start' if vprev is None else ('ok' if ov > ovmin else 'weak')
        if key not in done:
            f.write('%s,%d,%.6f,%.6f,%.1e,%.4f,%s,%d,%d,%g,%g,%s,%s,%s,%s\n' % (key, k, s.real, s.imag, gv, ov, flag, Ns, Nth, R, b, E('ORD', '6'), E('DAMP', '0'), E('GSRC', '0'), '/'.join(bg.split('/')[-3:])))
            f.flush()
        if E('SAVEVEC') == '1':
            np.savez('%s/%s_w%s.npz' % (out, name, key), chi=s, W=W, U=P.to_physical(W), r=G.r, th=G.th)
        hist.append((w, s)); vprev = v; Wprev = W
        print(name, key, 'chi %+.6f %+.6fi gv %.1e ov %.3f %s %.0fs' % (s.real, s.imag, gv, ov, flag, time.time() - t0), flush=True)
        del P, A0, A1, A2


if __name__ == '__main__':
    main()

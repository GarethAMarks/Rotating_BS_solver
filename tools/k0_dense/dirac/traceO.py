"""Follow a Dirac mode with an outgoing condition on the spinor: like followN.py (same csv, star number in the first column, resumable), for modes
with |Re chi| > mu - omega, which radiate matter. The Dirichlet rows of the eight spinor unknowns at the outer ring are replaced by
  W' + (1/r - i p) W = 0,   p^2 = (E^2/f - 1) g l/f,   E = chi + omega for dPsi and chi - omega for dPsi^*,
on the outgoing sheet (decaying for |E| < mu), with p linearised in chi about the current estimate and iterated. The factor with the metric
functions f, l, g keeps the gravitational redshift at the finite radius R. Below the threshold it reproduces the Dirichlet result.
usage: traceO.py NAME K CHI0 bg1.dat bg2.dat ...     env NS NTH LMAX RMAX BSTR ORD NK NK0 OUTDIR EQ as followL.py; set EQUIL=1; SAVEVEC=1"""
import csv, gc, os, re, sys, time
import numpy as np
import scipy.sparse as sps
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
import followL
from follow import E, normed, omega_of
from krylov import Shifted
from rot_modes import SpectralGrid, fd_weights, gauge_violation
from trackR import branch
from gauge_content import fit
LM = int(E('LMAX', '0'))


def wavenumber(P, En):
    """p and dp/dE at the outer ring"""
    G = P.G
    f, l, g = (np.mean(P.bg[k][-G.Nth:]) for k in 'flg')
    a = np.sqrt(f)                               # E/a is the local energy; branch() wants the threshold at 1
    p, s = branch(En / a), np.sqrt(g * l / f)
    return p * s, s * En / a ** 2 / p


def bc_rows(P, w, c):
    G = P.G; n, N = G.n, P.nu * G.n
    ws = np.arange(G.Ns - 5, G.Ns)
    wt = fd_weights((ws + 0.5) * G.ds, (G.Ns - 0.5) * G.ds, 1) / G.drds(G.s[-1])
    I0, J0, V0, I1, V1 = [], [], [], [], []
    for B in range(10, 18):
        p, dp = wavenumber(P, c + w if B < 14 else c - w)
        for j in range(G.Nth):
            row = B * n + G.ij(G.Ns - 1, j)
            for wi, x in zip(ws, wt):
                I0.append(row); J0.append(B * n + G.ij(wi, j)); V0.append(x)
            I0.append(row); J0.append(row); V0.append(1 / G.r1[-1] - 1j * (p - dp * c) - 1.0)      # -1 removes the Dirichlet entry
            I1.append(row); V1.append(-1j * dp)
    return sps.csr_matrix((V0, (I0, J0)), shape=(N, N)), sps.csr_matrix((V1, (I1, I1)), shape=(N, N))


def main():
    name, k, c0, bgs = sys.argv[1], int(sys.argv[2]), complex(sys.argv[3]), sys.argv[4:]
    G = SpectralGrid(Ns=int(E('NS', '110')), Nth=int(E('NTH', '14')), R=float(E('RMAX', '25')), b=float(E('BSTR', '8.5')), order=int(E('ORD', '6')))
    fn = '%s/%s.csv' % (E('OUTDIR', '.'), name)
    done = {r['omega']: complex(float(r['chi_re']), float(r['chi_im'])) for r in csv.DictReader(open(fn))} if os.path.exists(fn) else {}
    f = open(fn, 'a')
    if not f.tell():
        f.write('omega,k,chi_re,chi_im,gauge_viol,overlap,flag,Ns,Nth,R,b,order,damp,gsrc,background\n')
    H, W, v = [], None, None
    star = lambda b: '%.6f' % float(re.search(r'(\d+)\.dat$', b).group(1))
    for i, bg in enumerate(bgs):
        key, w, t0 = star(bg), omega_of(bg), time.time(); x = float(key)
        if key in done and i + 1 < len(bgs) and star(bgs[i + 1]) in done:
            H.append((x, done[key])); continue
        gc.collect()
        P, A = followL._load(bg, G, k)
        h = H[-3:]
        pred = done[key] if key in done else c0 if not h else sum(c * np.prod([(x - b[0]) / (a - b[0]) for b in h if b[0] != a]) for a, c in h)
        A, C = followL.project(P, A, followL.dirac_lmax_split(P, LM, pred.real > w and E('FLIP', '1') == '1')); lift = P.to_physical
        c, d, ov = pred, 1, np.nan
        for it in range(8):
            B0, B1 = bc_rows(P, w, c)
            S = Shifted(A[0] + C.T @ B0 @ C, A[1] + C.T @ B1 @ C, A[2], c + 3e-4j)
            q = S.pairs(W if W is None else C.T @ W, c, nk=int(E('NK', '16')) if W is not None else int(E('NK0', '40')), loose=True); del S
            L = []
            for s, X, r in q[:14]:
                if r < 1e-3:
                    u = normed(P, C @ X); o = abs(np.vdot(v, u)) if v is not None else np.nan
                    L.append(((o if v is not None else np.exp(-abs(s - pred) / 1e-2)) - abs(s - pred), s, X, r, o, u))
            if E('LIST') == '1':
                for x in sorted(L, key=lambda t: abs(t[1] - c)):
                    U = lift(C @ x[2]); a = (np.abs(U.reshape(P.nu, G.Ns, G.Nth)) ** 2).sum(2) * G.r1 ** 2 * G.drds(G.s)
                    if x[1].imag < 1e-3 or abs(x[1] - c) > .015 or x[3] > 1e-7:
                        continue
                    print('   %+.6f %+.6fi res %.0e gv %.1e  metric/dPsi/dPsi* %.2f %.2f %.2f  median r %.3g  gauge misfit %.3f %.3f' % (
                        x[1].real, x[1].imag, x[3], gauge_violation(P, U, x[1], rmax=20), *(np.array([a[:10].sum(), a[10:14].sum(), a[14:].sum()]) / a.sum()),
                        G.r1[np.searchsorted(np.cumsum(a[10:].sum(0)) / a[10:].sum(), .5)], fit(P, U, x[1], 10.)[0], fit(P, U, x[1], 1.)[0]), flush=True)
            if not L:
                print('  no pair', c, flush=True); continue
            _, s, W, res, ov, u = max(L, key=lambda t: t[0]); W = C @ W; d, c = abs(s - c), s
            if res < 5e-6 and d < 5e-4:          # p is linear in chi to 1e-7 over such a step
                break
        U = lift(W); gv = gauge_violation(P, U, c, rmax=20)
        if d > 5e-4 or v is not None and ov < .4:
            print(name, key, 'lost: chi %s step %.1e ov %.2f' % (c, d, ov), flush=True); break
        flag = 'start' if v is None else 'ok' if ov > .8 else 'weak'
        v = u; H.append((x, c))
        if key not in done:
            f.write('%s,%d,%.6f,%.6f,%.1e,%.4f,%s,%d,%d,%g,%g,%s,0,0,%s\n' % (key, k, c.real, c.imag, gv, ov, flag, G.Ns, G.Nth, G.R, G.b, E('ORD', '6'), '/'.join(bg.split('/')[-3:]))); f.flush()
        if E('SAVEVEC') == '1':
            np.savez('%s/%s_%s.npz' % (E('OUTDIR', '.'), name, key[:-7]), chi=c, U=U, r=G.r, th=G.th)
        print(name, key, 'omega %.5f chi %+.6f %+.6fi gv %.1e ov %.3f it %d res %.0e %.0fs' % (w, c.real, c.imag, gv, ov, it + 1, res, time.time() - t0), flush=True)
        del P, A, C, lift


if __name__ == '__main__':
    main()

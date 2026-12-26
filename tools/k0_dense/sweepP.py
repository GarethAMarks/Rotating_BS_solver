"""Every mode near a list of shifts, with canonical energy and flux, for a Proca star
(for a Dirac star the same table without energy and flux, columns E_sign 0 and nan).
usage: sweepP.py NAME bg.dat K e|o shift1,shift2,...      (env NS NTH LMAX RMAX BSTR LC LD NK0 PIV as scanL.py; RAD: radius at which N and F are read; OUTDIR)
Appends to OUTDIR/sweep_NAME.csv. E = -Re(chi) N: energy sign -1 means that emitting gravitational waves makes the mode grow, at the rate im_flux."""
import csv, os, sys, time
import numpy as np
R = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..')
sys.path[:0] = [R + '/k0_dense', R + '/open_problems_1223', R]
name, bg, k, par = sys.argv[1], sys.argv[2], int(sys.argv[3]), sys.argv[4]
os.environ['EQ'] = '1' if par == 'e' else '-1'
import followL
from follow import E, omega_of
from rot_modes import SpectralGrid, gauge_violation
from krylov import Shifted
from gauge_content import fit
from canonical_energy_proca import profile_proca
G = SpectralGrid(Ns=int(E('NS', '120')), Nth=int(E('NTH', '10')), R=float(E('RMAX', '60')), b=float(E('BSTR', '4')), order=6)
P, A = followL.load(bg, G, k)
dirac = 'matter=dirac' in open(bg).readline()
rad, found, w0 = [float(x) for x in E('RAD', '40,80').split(',')], [], omega_of(bg)
fn = '%s/sweep_%s.csv' % (E('OUTDIR', '.'), name)
new = not os.path.exists(fn)
f = open(fn, 'a')
if new:
    f.write('omega,k,parity,chi_re,chi_im,residual,gauge_viol,matter,gauge_misfit,E_sign,im_flux_r1,im_flux_r2,Ns,Nth,R,b,background\n')
for s0 in [complex(x) for x in sys.argv[5].split(',')]:
    t = time.time(); S = Shifted(*A, s0)
    q = S.pairs(nk=int(E('NK0', '50')), rtol=1e-6); del S
    for s, W, res in q:
        if any(abs(s - x) < 1e-7 + 1e-5 * abs(s) for x in found) or abs(s.imag) > float(E('IMMAX', '3e-3')):
            continue
        found.append(s); U = P.to_physical(W); n = G.n
        gv, mt = gauge_violation(P, U, s, rmax=30), np.linalg.norm(U[10 * n:]) / np.linalg.norm(U)
        r, N, F = (G.r1, np.zeros(G.Ns), np.full(G.Ns, np.nan)) if dirac else profile_proca(P, U, s)
        i, j = [np.argmin(abs(r - x)) for x in rad]
        mis = fit(P, U, s, 30.0)[0] if E('FIT', '1') == '1' and gv < .05 else np.nan
        row = '%.8f,%d,%s,%.9f,%.4e,%.0e,%.1e,%.3f,%.3f,%d,%.3e,%.3e,%d,%d,%g,%g,%s' % (
            w0, k, par, s.real, s.imag, res, gv, mt, mis, -np.sign(s.real * N[i]), *((np.nan, np.nan) if dirac else (-F[i] / N[i] / 2, -F[j] / N[j] / 2)), G.Ns, G.Nth, G.R, G.b, bg)
        f.write(row + '\n'); f.flush(); print(row, flush=True)
    print('# shift', s0, len(q), 'modes %.0fs' % (time.time() - t), flush=True)

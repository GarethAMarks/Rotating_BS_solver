"""trace.py m k eq chi0 w0 w1,w2,...   follow one mode branch through the listed stars (in order).
env NS NTH PF DAMP; writes out/trace_<tag>.txt lines: w chi.re chi.im gv dev"""
import sys, os, numpy as np
sys.path.insert(0, '/home/user/rotating_bs_solver/tools')
from rot_modes import SpectralGrid, Problem, qep_eigs, gauge_violation
m, k, eq = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3])
chi = complex(sys.argv[4]); w0 = float(sys.argv[5]); ws = sys.argv[6].split(',')
E = os.environ.get
Ns, Nth = int(E('NS', '120')), int(E('NTH', '8'))
pf = E('PF', '1' if (k == 0 and eq == 1) else '0') == '1'
tag = E('TAG', f'm{m}_k{k}_eq{eq}')
out = open(f'out/trace_{tag}.txt', 'a')
hist = [(w0, chi)]
for wstr in ws:
    w = float(wstr)
    if len(hist) >= 2:
        (wa, ca), (wb, cb) = hist[-2], hist[-1]
        if E('SQ') == '1':      # extrapolate chi^2 (k = 0 fundamental through chi^2 = 0)
            p2 = cb**2 + (cb**2 - ca**2) * (w - wb) / (wb - wa)
            pred = np.sqrt(p2 + 0j)
            if abs(pred.imag) > abs(pred.real): pred = 1j * abs(pred.imag)
        else:
            pred = cb + (cb - ca) * (w - wb) / (wb - wa)
    else:
        pred = hist[-1][1]
    G = SpectralGrid(Ns=Ns, Nth=Nth, R=float(E('RMAX', '150')), b=float(E('BSTR', '4')))
    bgf = f"bg_{E('BG', 'm%d' % m)}/w{wstr}.dat"
    hdr = open(bgf).readline()
    if 'matter=proca' in hdr:
        from rot_modes_proca import ProcaProblem as PP
    elif 'matter=dirac' in hdr:
        from rot_modes_dirac import DiracProblem as PP
    else:
        PP = Problem
    P = PP(bgf, G, kaz=k, eq_sector=eq)
    P.build(reduced=True, phase_fix=pf, damp=float(E('DAMP', '0')), gsrc=float(E('GSRC', '0')))
    A0, A1, A2 = P.matrices()
    sig, vec = qep_eigs(A0, A1, A2, pred, k=6)
    best = None
    for s, v in zip(sig, vec.T):
        gv = gauge_violation(P, P.to_physical(v), s, rmax=40)
        if gv < 1e-3 and s.imag > float(E('IMIN', '-1')) and (best is None or abs(s - pred) < abs(best[0] - pred)):
            best = (s, gv)
    if best is None:
        print(f'{w} lost (pred {pred})', flush=True); out.write(f'# {w} lost pred {pred.real:.6f} {pred.imag:.6f}\n'); break
    s, gv = best
    line = f'{w} {s.real:+.6f} {s.imag:+.6f} {gv:.1e} {abs(s-pred):.1e}'
    print(line, flush=True); out.write(line + '\n'); out.flush()
    hist.append((w, s))

"""Eigenvalues of rotating scalar/Proca/Dirac star perturbations near given targets.

usage: eig_spec.py bs2d.dat Ns Nth target1,target2,...   env: SPEC (1: axis-regular spectral angular
basis, default; 0: finite differences), KAZ (k), PF (phase fix; default 1 for k=0, forced off for k!=0), GSRC, DAMP, RMAX, BSTR, NEV, MAXIT (ARPACK iteration cap), EQ, OUT; Proca: LC (lorenz_c), LD (lorenz_damp). Scalar potential read from the header; SIGMA (solitonic, default .05), LAM (quartic, default 100)."""
import sys, os, time, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from rot_modes import Grid, SpectralGrid, Problem, qep_eigs, gauge_violation
from rot_modes_proca import ProcaProblem, lorenz_violation
from rot_modes_dirac import DiracProblem
E=os.environ.get
bg=sys.argv[1]; Ns=int(sys.argv[2]); Nth=int(sys.argv[3]); kaz=int(E('KAZ','0'))
R=float(E('RMAX','150')); b=float(E('BSTR','4'))
targets=[complex(t) for t in sys.argv[4].split(',')]
spec=E('SPEC','1')=='1'
G=(SpectralGrid if spec else Grid)(Ns=Ns,Nth=Nth,R=R,b=b,order=int(E('ORD','4')))
t=time.time()
hdr=open(bg).readline()
proca='matter=proca' in hdr
if 'matter=dirac' in hdr:
    P=DiracProblem(bg,G,kaz=kaz,eq_sector=int(E('EQ','1')))
elif proca:
    P=ProcaProblem(bg,G,kaz=kaz,eq_sector=int(E('EQ','1')),lorenz_c=float(E('LC','0')),lorenz_damp=float(E('LD','0')))
else:
    # scalar potential from the background header (Problem defaults to mini otherwise!); parameters via env
    pot=hdr.split('potential=')[1].split()[0] if 'potential=' in hdr else 'mini'
    kw={}
    if pot=='solitonic': kw=dict(potential='solitonic',sigma_sol=float(E('SIGMA','0.05')))
    elif pot in ('repulsive','quartic','massive'): kw=dict(potential='repulsive',lam=float(E('LAM','100')))
    elif pot!='mini': sys.exit('eig_spec: unknown potential '+pot)
    print('potential',pot,kw,flush=True)
    P=Problem(bg,G,kaz=kaz,eq_sector=int(E('EQ','1')),**kw)
# phase mode exists only for k=0 in the background-parity sector (EQ=1); PF in EQ=-1 corrupts the spectrum
P.build(reduced=True, phase_fix=(kaz==0 and int(E('EQ','1'))==1 and E('PF','1')=='1'), damp=float(E('DAMP','0')), gsrc=float(E('GSRC','0')))
A0,A1,A2=P.matrices(); print('build %.1fs n=%d nnz=%d'%(time.time()-t, A0.shape[0], A0.nnz), flush=True)
out=[]
for s0 in targets:
    t=time.time()
    sig,vec=qep_eigs(A0,A1,A2,s0,k=int(E('NEV','8')),maxiter=int(E('MAXIT')) if E('MAXIT') else None)
    print('target',s0,'%.1fs'%(time.time()-t), flush=True)
    for s,v in zip(sig,vec.T):
        U=P.to_physical(v)
        gv=gauge_violation(P,U,s,rmax=40)
        lv=lorenz_violation(P,U,s,rmax=40,rmin=float(E('RMIN','0.5'))) if proca else 0
        print('  chi %+.6f %+.6fi  gv %.1e  lv %.1e'%(s.real,s.imag,gv,lv), flush=True)
        out.append((s0,s,gv,lv))
if E('OUT'):
    import pickle; pickle.dump(out,open(E('OUT'),'wb'))

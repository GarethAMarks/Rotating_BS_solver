"""Eigenvalues of a Proca problem that are invariant under lorenz_c (physical) vs not (Lorenz-violating).
usage: lc_inv.py bg k eq targets   env NS NTH LCS (comma list) DAMP GSRC NEV"""
import sys, os, numpy as np
sys.path.insert(0,'/home/user/rotating_bs_solver/tools')
from rot_modes import SpectralGrid, qep_eigs, gauge_violation
from rot_modes_proca import ProcaProblem, lorenz_violation
E=os.environ.get
bg,k,eq=sys.argv[1],int(sys.argv[2]),int(sys.argv[3]); T=[complex(t) for t in sys.argv[4].split(',')]
res={}
for lc in [float(x) for x in E('LCS','0,1,2').split(',')]:
    G=SpectralGrid(Ns=int(E('NS','120')),Nth=int(E('NTH','8')),R=80,b=3)
    P=ProcaProblem(bg,G,kaz=k,eq_sector=eq,lorenz_c=lc,lorenz_damp=float(E('LD','0')))
    P.build(reduced=True,phase_fix=False,damp=float(E('DAMP','0.5')),gsrc=float(E('GSRC','0.05')))
    A0,A1,A2=P.matrices(); L=[]
    for t in T:
        sig,vec=qep_eigs(A0,A1,A2,t,k=int(E('NEV','10')),maxiter=300)
        for s,v in zip(sig,vec.T):
            if all(abs(s-x[0])>1e-7 for x in L):
                u=P.to_physical(v); L.append((s,gauge_violation(P,u,s,rmax=40),lorenz_violation(P,u,s,rmax=40,rmin=0.5)))
    res[lc]=L; print('lc',lc,'n',len(L),flush=True)
lcs=sorted(res); base=res[lcs[0]]
print('all lc0 eigenvalues:'); [print('  %+.6f%+.6fi gv %.1e lv %.1e'%(s.real,s.imag,g,l)) for s,g,l in sorted(base,key=lambda x:-x[0].imag)]
print('invariant eigenvalues (|diff|<2e-4 in all lorenz_c):')
for s,gv,lv in sorted(base,key=lambda x:-x[0].imag):
    ok=all(min(abs(s-y[0]) for y in res[l])<2e-4 for l in lcs[1:])
    if ok: print('  chi %+.6f%+.6fi gv %.1e lv %.1e'%(s.real,s.imag,gv,lv), ' '.join('%+.6f%+.6fi'%(min(res[l],key=lambda y:abs(s-y[0]))[0].real,min(res[l],key=lambda y:abs(s-y[0]))[0].imag) for l in lcs[1:]))

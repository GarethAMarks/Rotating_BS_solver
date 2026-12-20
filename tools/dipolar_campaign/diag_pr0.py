import sys, os, numpy as np
sys.path.insert(0,'/home/user/rotating_bs_solver/tools')
from rot_modes import SpectralGrid, qep_eigs, gauge_violation, jet_apply
from rot_modes_proca import ProcaProblem, lorenz_violation, UA0
bg=sys.argv[1]; k=int(sys.argv[2]); eq=int(sys.argv[3]); tg=complex(sys.argv[4])
E=os.environ.get
G=SpectralGrid(Ns=int(E('NS','120')),Nth=int(E('NTH','8')),R=float(E('RMAX','80')),b=float(E('BSTR','3')))
P=ProcaProblem(bg,G,kaz=k,eq_sector=eq,kappa=float(E('KAPPA',str(8*np.pi))),lorenz_c=float(E('LC','0')),lorenz_damp=float(E('LD','0')))
P.build(reduced=True,phase_fix=False,damp=float(E('DAMP','0.5')),gsrc=float(E('GSRC','0.05')))
A0,A1,A2=P.matrices(); sig,vec=qep_eigs(A0,A1,A2,tg,k=int(E('NEV','6')),maxiter=300)
n=G.n
for s,v in zip(sig,vec.T):
    U=P.to_physical(v)
    gv=gauge_violation(P,U,s,rmax=40); lv=lorenz_violation(P,U,s,rmax=40,rmin=0.5)
    dZ=np.abs(jet_apply(P,P.dZ,U,s)); i=np.argmax(dZ)
    a=sum(np.abs(U[B*n:(B+1)*n])**2 for B in range(UA0,UA0+8))**.5; h=sum(np.abs(U[B*n:(B+1)*n])**2 for B in range(10))**.5
    ia=np.argmax(a)
    fr=lambda f,sel: (f[sel]**2).sum()/(f**2).sum()
    print('chi %+.6f%+.6fi gv %.1e lv %.1e | dZ peak r=%.2f th=%.2f | dA peak r=%.2f th=%.2f | dA frac r<1 %.2f r>40 %.2f | h/dA %.2e'%(
        s.real,s.imag,gv,lv,G.r[i],G.th[i],G.r[ia],G.th[ia],fr(a,G.r<1),fr(a,G.r>40),h.max()/a.max()),flush=True)

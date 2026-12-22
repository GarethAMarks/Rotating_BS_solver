"""gvprof.py bg Ns Nth target: radial profile of the gauge-constraint violation |V| and field sizes for the
lowest-gv eigenvector near target (k from KAZ)."""
import sys, os, numpy as np
sys.path.insert(0,'/home/user/rotating_bs_solver/tools')
from rot_modes import SpectralGrid, Problem, qep_eigs, gauge_violation, jet_apply
E=os.environ.get
bg,Ns,Nth,t=sys.argv[1],int(sys.argv[2]),int(sys.argv[3]),complex(sys.argv[4]); kaz=int(E('KAZ','0'))
G=SpectralGrid(Ns=Ns,Nth=Nth,R=float(E('RMAX','30')),b=float(E('BSTR','3')),order=6)
P=Problem(bg,G,kaz=kaz,potential='solitonic',sigma_sol=0.05)
P.build(reduced=True,phase_fix=(kaz==0),damp=0.0,gsrc=0.0)
A0,A1,A2=P.matrices()
sig,vec=qep_eigs(A0,A1,A2,t,k=6,maxiter=100)
best=None
for s,v in zip(sig,vec.T):
    U=P.to_physical(v); g=gauge_violation(P,U,s,rmax=40)
    print('chi %+.6f %+.6fi gv %.1e'%(s.real,s.imag,g))
    if (E('ANY') or (abs(s.imag)<0.003 and abs(s.real)>0.003)) and (best is None or g<best[2]): best=(s,U,g)
s,U,g=best; print('profile for',s,g)
n=G.n; V=sum(np.abs(jet_apply(P,P.V[b],U,s))**2 for b in range(4))
h=sum(np.abs(U[B*n:(B+1)*n])**2 for B in range(10)); ph=sum(np.abs(U[B*n:(B+1)*n])**2 for B in range(10,len(U)//n))
r1=G.r1; Nt=G.Nth
for name,a in (('V2',V),('h2',h),('phi2',ph)):
    pr=a.reshape(G.Ns,Nt).sum(1); pr/=pr.max()
    print(name,' '.join('%.1f:%.0e'%(r1[i],pr[i]) for i in range(0,G.Ns,max(1,G.Ns//30))))
if E('ANG'):
    th=G.th1
    for name,a in (('V2',V),('h2',h),('phi2',ph)):
        pr=a.reshape(G.Ns,Nt).sum(0); pr/=pr.max()
        print(name,'theta',' '.join('%.2f:%.0e'%(th[j],pr[j]) for j in range(Nt)))

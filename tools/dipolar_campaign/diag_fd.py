import sys, os, numpy as np
sys.path.insert(0,'/home/user/rotating_bs_solver/tools')
from rot_modes import Grid, qep_eigs, gauge_violation
from rot_modes_proca import ProcaProblem, lorenz_violation
bg=sys.argv[1]; k=int(sys.argv[2]); eq=int(sys.argv[3]); tg=complex(sys.argv[4])
G=Grid(Ns=120,Nth=int(sys.argv[5]),R=80,b=3,compact2=True)
P=ProcaProblem(bg,G,kaz=k,eq_sector=eq); P.build(reduced=True,phase_fix=False,damp=0.5,gsrc=0.05)
A0,A1,A2=P.matrices(); sig,vec=qep_eigs(A0,A1,A2,tg,k=8,maxiter=300)
for s,v in zip(sig,vec.T):
    print('chi %+.6f%+.6fi gv %.1e lv %.1e'%(s.real,s.imag,gauge_violation(P,v,s,rmax=40),lorenz_violation(P,v,s,rmax=40,rmin=0.5)),flush=True)

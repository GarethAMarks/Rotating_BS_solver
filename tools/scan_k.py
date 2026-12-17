"""Shift-invert search for modes e^{i(k phi - chi t)} of a rotating BS background.
usage: scan_k.py bs2d.dat k eq_sector target1,target2,...   (complex targets for chi)
env: NS NTH (grid), NEV, MAXIT, OUT, POT (mini|repulsive|solitonic), LAM, SIG
Prints chi, gauge violation |V|/|grad h| (r<30; small = physical) and the scalar share of the norm."""
import sys, time, os, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from rot_modes import *
path=sys.argv[1]; kaz=int(sys.argv[2]); eqs=int(sys.argv[3]); targets=[complex(x) for x in sys.argv[4].split(',')]
Ns=int(os.environ.get('NS','120')); Nth=int(os.environ.get('NTH','16'))
G=Grid(Ns=Ns,Nth=Nth,R=150,b=4,order=4)
POT=os.environ.get('POT','mini'); LAM=float(os.environ.get('LAM','0')); SIG=float(os.environ.get('SIG','0.05'))
P=Problem(path,G,kaz=kaz,eq_sector=eqs,potential=POT,lam=LAM,sigma_sol=SIG); P.build(reduced=True)
A0,A1,A2=P.matrices(); n=G.n
seen=[]
out=open(os.environ.get('OUT','k_results.txt'),'a')
for s0 in targets:
    t=time.time()
    sig,vec=qep_eigs(A0,A1,A2,s0,k=int(os.environ.get("NEV","12")),maxiter=int(os.environ.get("MAXIT","3000")))
    for s,v in zip(sig,vec.T):
        if any(abs(s-x)<1e-6 for x in seen): continue
        seen.append(s)
        gv=gauge_violation(P,v,s,rmax=30)
        amp=np.linalg.norm(v[UA*n:(UB+1)*n])/np.linalg.norm(v)
        line='%s%s k=%d eq=%d Ns%d Nth%d target %s  sigma %+.6f %+.6fi gv %.1e dphi %.1e'%(os.path.basename(os.path.dirname(path)),('' if POT=='mini' else ' '+POT),kaz,eqs,Ns,Nth,s0,s.real,s.imag,gv,amp)
        print(line); out.write(line+'\n')
    out.flush()

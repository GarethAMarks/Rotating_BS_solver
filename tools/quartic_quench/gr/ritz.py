import sys,os,time
import sys,os; _t=os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','..'); sys.path[:0]=[os.path.join(_t,'open_problems_1223'),_t]
from follow import *
bg,k,s0,nk=sys.argv[1],int(sys.argv[2]),complex(sys.argv[3]),int(sys.argv[4])
G=SpectralGrid(Ns=int(E('NS')),Nth=int(E('NTH')),R=float(E('RMAX')),b=float(E('BSTR')),order=6)
t=time.time(); P,A=load(bg,G,k); t1=time.time(); S=Shifted(*A,s0); t2=time.time(); pr=S.pairs(nk=nk,loose=True)
print('build %.0f lu %.0f krylov %.0f n %d'%(t1-t,t2-t1,time.time()-t2,A[0].shape[0]))
for s,W,res in pr[:25]:
    U=P.to_physical(W); n=G.n; print('%+.6f%+.6fi res %.0e matter %.2f gv %.1e'%(s.real,s.imag,res,np.linalg.norm(U[10*n:])/np.linalg.norm(U),gauge_violation(P,U,s,rmax=30)))

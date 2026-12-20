import sys; sys.path.insert(0,'/home/user/rotating_bs_solver/tools')
import numpy as np, rot_modes_proca as RP
from rot_modes import Grid
bg=sys.argv[1]
G=Grid(Ns=400,Nth=4,R=60,b=4.5,order=4)
P=RP.ProcaProblem('/home/user/aud/bg/%s/bs2d.dat'%bg,G)
for a in range(4):
    v=np.abs(P.A[a].v).reshape(G.Ns,G.Nth)
    print('A%d'%a,' '.join('%.2f:%.3g/%.3g'%(G.r1[i],v[i,-1],v[i,0]) for i in range(0,120,6)))
print('attrs',[k for k in vars(P) if not k.startswith('_')][:60])

import sys; sys.path.insert(0,'/home/user/rotating_bs_solver/tools')
import numpy as np, rot_modes_proca as RP
from rot_modes import SpectralGrid
store=[]; orig=RP.jet_apply
def wrap(*a):
    r=orig(*a); store.append(r); return r
RP.jet_apply=wrap
bg,Ns,b=sys.argv[1],int(sys.argv[2]),float(sys.argv[3])
G=SpectralGrid(Ns=Ns,Nth=int(sys.argv[5]) if len(sys.argv)>5 else 12,R=float(sys.argv[4]) if len(sys.argv)>4 else 60,b=b,order=6)
P=RP.ProcaProblem('/home/user/aud/bg/%s/bs2d.dat'%bg,G)
store.clear(); P.build(reduced=True,phase_fix=True,damp=0.5,gsrc=0.05)
A=np.sqrt(sum(np.abs(F.v)**2 for F in P.A))
print(bg,Ns,b,'|A| peak at r=%.3f th=%.2f'%(G.r[A.argmax()],G.th[A.argmax()]))
for i,res in enumerate(store[:8]):
    a=np.abs(res); k=a.argmax(); 
    # radial profile of max residual
    prof=a.reshape(G.Ns,G.Nth).max(1)
    top=np.argsort(prof)[-3:][::-1]
    print(' row%d max %.2e at r=%.3f th=%.2f; top radii %s; dr there %.3f'%(i,a[k],G.r[k],G.th[k],np.round(G.r1[top],3),G.drds(G.s[k//G.Nth])/G.Ns))
for i in (1,2):
    a=np.abs(store[i]).reshape(G.Ns,G.Nth).max(1)
    print(' row%d profile'%i,' '.join('%.3f:%.1e'%(G.r1[j],a[j]) for j in range(12)))

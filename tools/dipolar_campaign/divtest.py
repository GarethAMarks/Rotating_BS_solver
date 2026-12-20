"""Divergence identity of the linearised Proca operator: for h = 0 (any dA), nabla^b dP_b = -mu^2 dZ exactly.
Evaluates both sides on a smooth test perturbation and reports the relative mismatch (by region)."""
import sys, numpy as np
sys.path.insert(0,'/home/user/rotating_bs_solver/tools')
from rot_modes import Grid, jet_apply, T, X, Y, Z
from rot_modes_proca import ProcaProblem, UA0, UB0
bg=sys.argv[1]; kaz=int(sys.argv[2]) if len(sys.argv)>2 else 0
G=Grid(Ns=int(sys.argv[3]) if len(sys.argv)>3 else 160, Nth=int(sys.argv[4]) if len(sys.argv)>4 else 24, R=60, b=3, order=4)
P=ProcaProblem(bg,G,kaz=kaz,eq_sector=1); P.build(reduced=True,phase_fix=False)
n=G.n; chi=0.013
U=np.zeros(P.nu*n,complex)
env=np.exp(-G.r**2/60.)
for a in range(4):
    U[(UA0+a)*n:(UA0+a+1)*n]=P.A[a].v*env*(1+0.3*G.z/(1+G.r))     # same parities as A0 (k=0, eq +1 sector)
    U[(UB0+a)*n:(UB0+a+1)*n]=np.conj(P.A[a].v)*env*(1-0.2*G.r**2/(10+G.r**2))
Xr=[jet_apply(P,P.P[b],U,chi) for b in range(4)]      # dP_b at the nodes (charge +1)
dZ=jet_apply(P,P.dZ,U,chi)
q=1; w=P.omega; m=P.m
par=[(P.A[b].pax,P.A[b].peq) for b in range(4)]
def d(F,which,pa,pe): return G.deriv(F,which,pa,pe)
div=np.zeros(n,complex)
for a in range(4):
    for b in range(4):
        gab=P.gi[a][b].v
        if not np.any(gab): continue
        if a==T: da=1j*(q*w-chi)*Xr[b]
        elif a==X: da=d(Xr[b],'x',*par[b])
        elif a==Z: da=d(Xr[b],'z',*par[b])
        else:
            lam=q*m+kaz
            v=1j*lam*Xr[b]
            if b==X: v=v-Xr[Y]
            if b==Y: v=v+Xr[X]
            da=v/G.x
        for c in range(4): da=da-P.Gam[c][a][b].v*Xr[c]
        div+=gab*da
lhs=div; rhs=-P.mu2*dZ
mis=np.abs(lhs-rhs); sc=np.abs(rhs).max()
print(bg,'max|div+mu2 dZ|/max|mu2 dZ| = %.2e'%(mis.max()/sc))
for lab,sel in (('r<1',G.r<1),('1<r<4',(G.r>1)&(G.r<4)),('4<r<12',(G.r>4)&(G.r<12)),('axis th<.2',G.th<0.2),('off-axis th>.4, r<12',(G.th>0.4)&(G.r<12))):
    print('  %-22s %.2e'%(lab,mis[sel].max()/sc))
i=np.argmax(mis); print('  worst at r=%.2f th=%.3f'%(G.r[i],G.th[i]))

#!/usr/bin/env python3
"""Checks of tools/rot_modes_proca.py on a Proca bs2d.dat.

Pure-gauge test: h = L_xi g, dA = L_xi A (any xi) solve the NON-reduced linearised equations; the
printed residuals (relative to the same with dA dropped) must fall at the FD order (4th) on refinement.
usage: proca_gauge_test.py bs2d.dat [k]"""
import sys, numpy as np
import os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from rot_modes_proca import *
from rot_modes import HCOMP
bg=sys.argv[1]; sig=0.05; kz=int(sys.argv[2]) if len(sys.argv)>2 else 0
for Ns,Nth in [(60,8),(120,16),(240,32)]:
    G=Grid(Ns=Ns,Nth=Nth,R=60,b=3.5)
    P=ProcaProblem(bg,G,kaz=kz); P.build(reduced=False)
    n=G.n; x,z,r=G.x,G.z,G.r
    e=np.exp(-r**2/8)
    px=(-1)**kz; xk=x**kz
    xi=[Field(xk*e*(1+0.3*z**2)+0j,px,1),Field(xk*x*e+0j,-px,1),Field(0.5*xk*x*e*(1+0.2*z**2)+0j,-px,1),Field(xk*z*np.exp(-r**2/10)+0j,px,-1)]
    def pf(F, get, c, idx, q, kk=kz):
        # partial with e^{i(kk phi - sig t)} dependence
        out = P._partial_field(get, c, idx, q, (F.pax, F.peq))
        if c == 2 and kk: out = Field(out.v + 1j*kk*F.v/G.x, out.pax, out.peq, out.q)
        if c == 0: out = Field(out.v - 1j*sig*F.v, out.pax, out.peq, out.q)
        return out
    gi=P.gi
    # nabla_a xi_b
    dxi=[[None]*4 for _ in range(4)]
    for a in range(4):
        for b in range(4):
            Fp=pf(xi[b], lambda i: xi[i].v, a, (b,), 0)
            v=Fp.v.copy()
            for d in range(4): v=v-P.Gam[d][a][b].v*xi[d].v
            dxi[a][b]=v
    U=np.zeros(P.nu*n,complex)
    for k,(a,b) in enumerate(HCOMP):
        U[k*n:(k+1)*n]=dxi[a][b]+dxi[b][a]
    xiu=[Field(sum(gi[c][d].v*xi[d].v for d in range(4)), *([1,-1,-1,1][c:c+1]+[1]) ) for c in range(4)]
    xiu=[Field(xiu[c].v, *idx_parity((c,)), 0) for c in range(4)]
    for B0,Ab,q in ((10,P.A,1),(14,P.Ac,-1)):
        for b in range(4):
            v=np.zeros(n,complex)
            for c in range(4):
                dA=pf(Ab[b], lambda i: Ab[i].v, c, (b,), q, 0)
                # remove the -i sig piece added for c=0: the background has no e^{-i sig t}
                if c==0: dA=Field(dA.v+1j*sig*Ab[b].v,dA.pax,dA.peq,q)
                v+=xiu[c].v*dA.v
                dxu=pf(xiu[c], lambda i: xiu[i].v, b, (c,), 0)
                v+=Ab[c].v*dxu.v
            U[(B0+b)*n:(B0+b+1)*n]=v
    rows=P.row_jets()
    sel=(G.r>1)&(G.r<15)
    allres=[jet_apply(P,J,U,sig) for J in rows]
    k=np.argmax(np.abs(allres[11])*sel); print("  max Px at r=%.2f th=%.3f"%(G.r[k],G.th[k]), "median Px res %.1e"%np.median(np.abs(allres[11][sel])), "median E res", " ".join("%.1e"%np.median(np.abs(a[sel])) for a in allres[:10]))
    res=[np.abs(jet_apply(P,J,U,sig)[sel]).max() for J in rows]
    # reference: the same with the matter perturbation dropped
    U2=U.copy(); U2[10*n:]=0
    ref=[np.abs(jet_apply(P,J,U2,sig)[sel]).max() for J in rows]
    print('  dZ res %.1e  ref |nabla.dA| %.1e'%(np.abs(jet_apply(P,P.dZ,U,sig)[sel]).max(), sum(np.abs(jet_apply(P,J,U,sig)[sel]).max() for J in [])+np.abs(U[10*n:11*n][sel]).max()))
    print(Ns,Nth,'E rows res/ref', ' '.join('%.1e'%(a/max(b,1e-30)) for a,b in zip(res[:10],ref[:10])))
    print('      Proca rows res/ref', ' '.join('%.1e'%(a/max(b,1e-30)) for a,b in zip(res[10:],ref[10:])), ' abs', ' '.join('%.1e'%a for a in res[10:]))

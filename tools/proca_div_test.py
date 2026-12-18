#!/usr/bin/env python3
"""Identity check for tools/rot_modes_proca.py: nabla^b dP_b = -mu^2 dZ for any smooth perturbation
on an on-shell background; the printed |div dP + mu^2 Z| must fall on refinement.
usage: proca_div_test.py bs2d.dat k"""
import sys, numpy as np
import os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from rot_modes_proca import *
from rot_modes import HCOMP
bg=sys.argv[1]; kz=int(sys.argv[2]); sig=0.05
for Ns,Nth in [(60,8),(120,16),(240,32)]:
    G=Grid(Ns=Ns,Nth=Nth,R=60,b=3.5)
    P=ProcaProblem(bg,G,kaz=kz); P.build(reduced=True)
    n=G.n; x,z,r=G.x,G.z,G.r
    U=np.zeros(P.nu*n,complex)
    for B in range(P.nu):
        pa,pe=P.upa[B],P.upe[B]
        k=0 if pa>0 else 1
        f=x**k*np.exp(-r**2/(6+B%3))*(1+0.3*z**2+0.1*B*x**2)
        if pe<0: f=f*z
        U[B*n:(B+1)*n]=f
    q=1
    dP=[jet_apply(P,J,U,sig) for J in P.P]
    Zv=jet_apply(P,P.dZ,U,sig)
    # covariant divergence of the covector dP_b (charge +1, azimuthal m+kz, e^{-i sig t})
    pm=(-1)**(P.m+kz)
    comps=[Field(dP[b],pm*[1,-1,-1,1][b],[1,1,1,-1][b]*P.upe[10]*1,1) for b in range(4)]
    div=np.zeros(n,complex)
    for b in range(4):
        for c in range(4):
            if not np.any(P.gi[c][b].v): continue
            Fp=P._partial_field(lambda i: comps[i].v, c, (b,), 1, (comps[b].pax, comps[b].peq))
            v=Fp.v.copy()
            if c==0: v=v-1j*sig*comps[b].v
            if c==2 and kz: v=v+1j*kz*comps[b].v/G.x
            for d in range(4): v=v-P.Gam[d][c][b].v*comps[d].v
            div+=P.gi[c][b].v*v
    sel=(G.r>1)&(G.r<15)&(G.th>0.3)
    print(Ns,Nth,'|div dP + mu2 Z| %.2e   |mu2 Z| %.2e  |div dP| %.2e'%(np.abs(div+P.mu2*Zv)[sel].max(),np.abs(P.mu2*Zv)[sel].max(),np.abs(div)[sel].max()))

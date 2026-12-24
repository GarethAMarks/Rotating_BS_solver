"""overlap of the slow k=1 modes with a rigid translation of the scalar field"""
import sys
H=__import__('os').path.join(__import__('os').path.dirname(__import__('os').path.abspath(__file__)),'..'); sys.path[:0]=[H+'/open_problems_1223',H]
import numpy as np, os
import krylov
from follow import load
from rot_modes import SpectralGrid,UA,UB,X,Y
from spectral_trunc import assemble
bg,s=os.environ['BG'],complex(os.environ['S'])
G=SpectralGrid(Ns=int(os.environ['NS']),Nth=int(os.environ['NTH']),R=float(os.environ['RMAX']),b=1.,order=6)
P,_=load(bg,G,1,matrices=False); P.build(reduced=True,phase_fix=False,damp=0.,gsrc=0.); A,R=assemble(P,0,12)
S=krylov.Shifted(*A,s); w=np.sqrt(G.r*G.drds(np.repeat(G.s,G.Nth))); n=G.n
ov=lambda a,b:abs(np.vdot(a*w,b*w))/np.linalg.norm(a*w)/np.linalg.norm(b*w)
dx,dy=P.dphi[X].v,P.dphi[Y].v
for c,W,r in S.pairs(nk=40,loose=True):
    if r<1e-6 and abs(c)<.04:
        U=P.to_physical(R@W); a,b=U[UA*n:(UA+1)*n],U[UB*n:(UB+1)*n]
        print('%.5f%+.5fi'%(c.real,c.imag),'overlap A %.4f %.4f  B %.4f %.4f'%(ov(a,dx-1j*dy),ov(a,dx+1j*dy),ov(b,dx.conj()-1j*dy.conj()),ov(b,dx.conj()+1j*dy.conj())),flush=True)

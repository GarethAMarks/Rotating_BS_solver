import sys; sys.path.insert(0,'/home/user/rotating_bs_solver/tools')
from rot_modes import SpectralGrid, Problem
bg='/home/user/aud/bg/s1hr_w0.13393/bs2d.dat'
import os
NTH=int(os.environ.get('NTH','12'))
for Ns,R,b in [(200,70,2.5)]:
    G=SpectralGrid(Ns=Ns,Nth=NTH,R=R,b=b,order=6)
    P=Problem(bg,G,potential='solitonic',sigma_sol=0.05); P.build(reduced=True,phase_fix=True,damp=0.5,gsrc=0.05)
    print(Ns,R,b,'KG residual %.2e'%max(P.phase_residual.values()),flush=True)

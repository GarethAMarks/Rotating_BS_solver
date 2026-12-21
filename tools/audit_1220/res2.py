import sys; sys.path.insert(0,'/home/user/rotating_bs_solver/tools')
from rot_modes import SpectralGrid
from rot_modes_proca import ProcaProblem
from rot_modes_dirac import DiracProblem
for bg,Ns,Nth in [('p1hr_w0.58',80,12),('p1hr_w0.58',200,12),('p1hr_w0.58',120,20),('p1_w0.58',120,12),('p1_w0.60',120,12),('d5_w0.50',200,12)]:
    G=SpectralGrid(Ns=Ns,Nth=Nth,R=60 if bg[0]=='p' else 80,b=2.5 if bg[0]=='p' else 3,order=6)
    P=(ProcaProblem if bg[0]=='p' else DiracProblem)('/home/user/aud/bg/%s/bs2d.dat'%bg,G)
    P.build(reduced=True,phase_fix=True,damp=0.5,gsrc=0.05)
    r=P.phase_residual; k=max(r,key=r.get)
    print(bg,Ns,Nth,'max residual %.2e (%s)'%(r[k],k), flush=True)

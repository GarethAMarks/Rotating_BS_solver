import sys; sys.path.insert(0,'/home/user/rotating_bs_solver/tools')
from rot_modes import SpectralGrid
from rot_modes_proca import ProcaProblem
from rot_modes_dirac import DiracProblem
for bg,Ns,R,b in [('p1hr_w0.58',160,60,3.5),('p1hr_w0.58',160,60,4),('p1hr_w0.58',200,60,4),('p1hr_w0.58',160,40,4),('p1_w0.555',200,60,4),('p1_w0.555',200,40,4)]:
    G=SpectralGrid(Ns=Ns,Nth=12,R=R,b=b,order=6)
    P=(ProcaProblem if bg[0]=='p' else DiracProblem)('/home/user/aud/bg/%s/bs2d.dat'%bg,G)
    P.build(reduced=True,phase_fix=True,damp=0.5,gsrc=0.05)
    r=P.phase_residual; print(bg,Ns,R,b,'max residual %.2e'%max(r.values()), flush=True)

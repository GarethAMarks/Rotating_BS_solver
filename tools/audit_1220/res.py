import sys,os; sys.path.insert(0,'/home/user/rotating_bs_solver/tools')
from rot_modes import SpectralGrid
from rot_modes_proca import ProcaProblem
from rot_modes_dirac import DiracProblem
for bg in sys.argv[1:]:
    G=SpectralGrid(Ns=120,Nth=12,R=60 if 'p1' in bg else 80,b=2.5 if 'p1' in bg else 3,order=6)
    P=(ProcaProblem if bg.startswith('p') else DiracProblem)('/home/user/aud/bg/%s/bs2d.dat'%bg,G)
    P.build(reduced=True,phase_fix=True,damp=0.5,gsrc=0.05)
    print(bg, 'max matter residual %.2e'%max(P.phase_residual.values()), flush=True)

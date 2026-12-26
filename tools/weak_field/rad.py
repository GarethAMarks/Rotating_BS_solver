import sys; sys.path.insert(0,'/home/user/rotating_bs_solver/tools')
from radial_modes import *
for pc,R in ((.0015,260.),(.003,180.),(.006,130.)):
    o=[]
    for h in (.4,.2):
        pb=RadialProblem(Potential('mini'),R=R,N=int(R/h)); bg=pb.background(pc); s=pb.modes(3).real[:3]; o.append((bg['w'],*s))
    r=[(4*b-a)/3 for a,b in zip(*o)]; e=1-r[0]; print(pc,'omega %.8f'%r[0],[ '%.5f'%(abs(x)**.5/e) for x in r[1:]],flush=True)

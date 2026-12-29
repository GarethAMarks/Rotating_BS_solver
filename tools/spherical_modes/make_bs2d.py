"""write a star as a solver restart file bs2d.dat (isotropic radius): make_bs2d.py STAR Nr Nth Lscale OUT"""
import sys,pickle,numpy as np; from background import Tab;
from scipy.integrate import solve_ivp; from scipy.interpolate import CubicSpline
b=pickle.load(open(sys.argv[1]+'.pkl','rb')); Nr,Nt=int(sys.argv[2]),int(sys.argv[3]); L=float(sys.argv[4]); Rm=b['Ro']; M=b['M']
rho0=(Rm-M+np.sqrt(Rm*Rm-2*M*Rm))/2
g=lambda x,y:[(1/np.sqrt(1-2*b['bg'](np.array(np.exp(x)))[0]/np.exp(x)))]
x=np.linspace(np.log(Rm),np.log(1e-3),6000); s=solve_ivp(g,(x[0],x[-1]),[np.log(rho0)],t_eval=x,rtol=1e-10,atol=1e-12,method='LSODA'); lr=CubicSpline(s.y[0][::-1],x[::-1])
xi=np.linspace(0,1,Nr)[:-1]; rho=L*xi/(1-xi); r=np.where(rho<=rho0,np.exp(lr(np.log(np.maximum(rho,np.exp(s.y[0][-1]))))),rho*(1+M/2/np.maximum(rho,1e-9))**2)
y=b['bg'](np.minimum(r,Rm)); f=np.where(r<Rm,np.exp(2*y[1]),((1-M/2/np.maximum(rho,1e-9))/(1+M/2/np.maximum(rho,1e-9)))**2); psi2=np.where(rho>0,r/np.maximum(rho,1e-30),0); psi2[rho<2e-3]=psi2[rho>=2e-3][0]; l=f*psi2**2
ph=np.where(r<Rm,y[2],0); th=np.linspace(0,np.pi/2,Nt)
with open(sys.argv[5],'w') as F:
    F.write('# rotating star profile: matter=scalar potential=solitonic m=0 kappa=25.1327412287 omega=%.14f\n# radial map xi(r): L=%g cluster0(fraction=0 ra=0 rb=1 delta=1) cluster1(fraction=0 ra=0 rb=1 delta=1)\n# i j r theta f l g W phi\n'%(b['w'],L))
    for i in range(len(rho)):
        for j in range(Nt): F.write('%d %d %.14e %.14e %.14e %.14e 1.0 0.0 %.14e\n'%(i,j,rho[i],th[j],f[i],l[i],ph[i]))

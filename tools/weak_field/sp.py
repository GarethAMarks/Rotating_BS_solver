"""sp.py l Nr Nl R : Newtonian (Schroedinger-Poisson) spectrum of the ground state with orbital number l, all k and both parities.
Rows: chi/(1-omega) in the sign convention of the relativistic tables. 'same': perturbation in the spin component of the star (Bogoliubov problem,
identical for scalar, Dirac, Proca). 'flip': single-particle levels in the star's potential, e(n,parity,j)-E, for the other spin components."""
import sys, os; sys.path.insert(0,'/home/user/rotating_bs_solver/tools/quartic_quench/weak_field')
from gpp import *
l,Nr,Nl,R=int(sys.argv[1]),int(sys.argv[2]),int(sys.argv[3]),float(sys.argv[4])
s=Star(l,Nr=Nr,Nl=Nl,R=R); s.background(0.); E=abs(s.E); tag='%d,%d,%d,%g'%(l,Nr,Nl,R)
f=open('sp_l%d_%d_%d_%g.csv'%(l,Nr,Nl,R),'w'); f.write('l,Nr,Nl,R,kind,k_or_n,parity,re,im,Esign\n')
f.write('%s,E,0,0,%.10f,0,0\n'%(tag,s.E))
kin=float(s.c@s.T@s.c); f.write('%s,kin,0,0,%.10f,0,0\n'%(tag,kin))
for k in range(0,l+4 if l<6 else l+3):
    for par in (0,1):
        w,v,en,nm,neg=s.bdg(k,par,True)
        for j in np.argsort(abs(w))[:60]: f.write('%s,same,%d,%d,%.8f,%.8f,%d\n'%(tag,k,par,-w[j].real/E,w[j].imag/E,int(np.sign(en[j]))))
for n in range(0,l+8):
    for par in (0,1):
        ls,a=s.ang(n,par); e=sl.eigvalsh(s.kin(ls)+s.mul(a,s.V,a))[:8]
        for x in e: f.write('%s,flip,%d,%d,%.8f,0,1\n'%(tag,n,par,(x-s.E)/E))
print(l,'E',s.E,'virial 3kin/|E|',3*kin/E, 'neg done')

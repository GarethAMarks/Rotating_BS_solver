"""modes.py m lam2(=lam M^2/8pi) k par : lowest modes with energy sign; E, res check at given Nr Nl"""
import sys; sys.path.insert(0,'.')
from gpp import *
def star(m,lt,Nr=44,Nl=12):
    R=max({1:70,2:110,3:150,4:200,5:240,6:290}[m],1.7*np.pi*np.sqrt(lt)+30*m); s=Star(m,Nr=Nr,Nl=Nl,R=R); s.background(0.); c,E=s.c,s.E
    for g in np.linspace(0,min(lt,3),4)[1:].tolist()+(np.geomspace(3,lt,int(np.log(lt/3)/.35)+2)[1:].tolist() if lt>3 else []): c,E=s.background(4*np.pi*g,c,E)
    return s
if __name__=='__main__':
    m,lt,M=int(sys.argv[1]),float(sys.argv[2]),float(sys.argv[3]); s=star(m,lt); print('E',s.E,'omega_newt',1+M*M*s.E)
    for k in map(int,sys.argv[4].split(',')):
        for par in (0,1):
            w,v,en,nm,neg=s.bdg(k,par,True); i=np.argsort(abs(w))[:14]
            print('k',k,'par',par,'neg',neg,'physical chi (GR sign):',' '.join('%+.5f%s%s'%(-w[j].real*M*M,'%+.5fi'%(w[j].imag*M*M) if abs(w[j].imag)>1e-7 else '','(-)' if en[j]<0 else '') for j in i))

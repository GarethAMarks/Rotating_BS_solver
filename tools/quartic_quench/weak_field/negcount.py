"""negcount.py m lt M kmax : number and range of the negative-energy modes per sector in the weak-field limit"""
import sys; from modes import *
m,lt,M,K=int(sys.argv[1]),float(sys.argv[2]),float(sys.argv[3]),int(sys.argv[4]); s=star(m,lt,Nr=48,Nl=15)
for k in range(1,K+1):
    for par in (0,1):
        w,v,en,nm,neg=s.bdg(k,par,True); x=-w.real*M*M; q=np.sort(x[(en<0)&(abs(x)<.2)])
        print(m,k,'eo'[par],len(q),' '.join('%.4f'%a for a in q),'maxIm %.1e'%(abs(w.imag).max()*M*M),flush=True)

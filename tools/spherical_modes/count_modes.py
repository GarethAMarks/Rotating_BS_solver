"""count_modes.py STAR l X : growing modes in 0<Re chi<X, 2e-5<Im chi<Y=6.6/Rw, phase of det A sampled finely enough to exclude 2 pi slips (largest rate ~16 Rw)"""
import sys,os,pickle,json,time,numpy as np,polar_modes as pm
from background import Tab
np.seterr(all='ignore'); t=time.time(); n,l,X=sys.argv[1],int(sys.argv[2]),float(sys.argv[3]); fac=float(os.environ.get('FAC','1')); b=pickle.load(open(n+'.pkl','rb')); S=pm.Star(b,l); DEL=2e-5; X0=.0015 if l<2 else .004; Y=6.6/b['Rw']; st=.09/b['Rw']*fac; big=0.
h=.05/b['Rw']; TT=-np.angle(S.logdet(.5*X+.3j*Y+h)[1]/S.logdet(.5*X+.3j*Y-h)[1])/2/h; D=lambda z:S.logdet(z)[1]*np.exp(1j*z.real*TT)
def seg(p,q,fp,fq):
    d=np.angle(fq/fp); m=(p+q)/2
    if abs(q-p)<1e-10: return d
    f=D(m); d1,d2=np.angle(f/fp),np.angle(fq/f)
    return d if max(abs(d),abs(d1),abs(d2))<.8 and abs(d1+d2-d)<1e-6 else seg(p,m,fp,f)+seg(m,q,f,fq)
try: ms=[m[0] for m in json.load(open('out/%s_l%d.json'%(n,l)))['modes']]
except Exception: ms=[]
v=[X0+1j*DEL,X+1j*DEL,X+1j*Y,1j*Y,1j*X0,X0+1j*DEL]; tot=0.
for i,(p,q) in enumerate(zip(v,v[1:])):
    P=p+(q-p)*np.linspace(0,1,max(4,int(abs(q-p)/st)+1))
    if i==0: P=np.unique(np.concatenate([P.real,[x for x in ms if X0<x<X]]))+1j*DEL
    f=[D(z) for z in P]; g=np.angle(np.array(f[1:])/np.array(f[:-1])); tot+=sum(seg(P[j],P[j+1],f[j],f[j+1]) for j in range(len(P)-1)); big=max(big,np.median(abs(g)))
c=tot/2/np.pi; json.dump(dict(star=n,l=l,X=X,Y=Y,DEL=DEL,step=st,count=c),open('out/cnt_%s_l%d.json'%(n,l),'w')); print('%s l=%d growing count %.3f (X %.2f Y %.3f, median phase step %.2f) %.0f s'%(n,l,c,X,Y,big,time.time()-t),flush=True)

"""scalar-radiating range: scalar_radiating.py STAR l XA XB : modes with XA<Re chi<XB and winding counts, boundary data evaluated exactly at every point"""
import sys,pickle,json,time,numpy as np,polar_modes as pm
from background import Tab
np.seterr(all='ignore'); n,l,XA,XB=sys.argv[1],int(sys.argv[2]),float(sys.argv[3]),float(sys.argv[4]); b=pickle.load(open(n+'.pkl','rb')); S=pm.Star(b,l,linear=True); DEL=2e-5; t=time.time()
DX=.03/b['Rw']; h=1e-3; m=(XA+XB)/2+.1j; TT=-np.angle(S.logdet(m+h)[1]/S.logdet(m-h)[1])/2/h
D=lambda z:S.logdet(z)[1]*np.exp(1j*z.real*TT)
def seg(p,q,fp,fq,n=0):
    d=np.angle(fq/fp); m=(p+q)/2
    if abs(q-p)<1e-9: return d
    f=D(m); d1,d2=np.angle(f/fp),np.angle(fq/f)
    if max(abs(d),abs(d1),abs(d2))<.8 and abs(d1+d2-d)<1e-6: return d
    return seg(p,m,fp,f,n+1)+seg(m,q,f,fq,n+1)
def line(p,q,k=0,ms=()):
    k=max(4,int(abs(q-p)/(.046*float(__import__('os').environ.get('FAC','1'))/b['Rw']))+1); P=p+(q-p)*np.linspace(0,1,k)
    if len(ms): P=np.unique(np.concatenate([P.real,[x for x in ms if p.real<x<q.real]]))+1j*p.imag
    f=[D(z) for z in P]; return sum(seg(P[i],P[i+1],f[i],f[i+1]) for i in range(len(P)-1))
xs=np.arange(XA,XB,DX); q=[D(x+0j) for x in xs]; modes=[]
for j in range(len(xs)-1):
    if abs(np.angle(q[j+1]/q[j]))<1.: continue
    z,_,d=S.refine((xs[j]+xs[j+1])/2+0j)
    if np.isfinite(z) and d<1e-10 and abs(z.real-xs[j])<4*DX and not any(abs(z-m[0])<1e-9 for m in modes): modes.append((z,d))
nl=int((XB-XA)/DX/4); lo=line(XA+1j*DEL,XB+1j*DEL,nl,[z.real for z,_ in modes]); up=(lo+line(XB+1j*DEL,XB+.4j,20)+line(XB+.4j,XA+.4j,20)+line(XA+.4j,XA+1j*DEL,20))/2/np.pi
json.dump(dict(star=n,l=l,X0=XA,X=XB,DEL=DEL,upper=up,modes=[[z.real,z.imag,d] for z,d in modes]),open('out/hi_%s_l%d_%g.json'%(n,l,XA),'w'))
print('HI %s l=%d '%(n,l)+'%g-%g'%(XA,XB)+' growing (Im>%.0e) counted %.3f; modes'%(DEL,up),[(round(z.real,5),float('%.2e'%z.imag)) for z,_ in modes][:60],'%.0f s'%(time.time()-t),flush=True)

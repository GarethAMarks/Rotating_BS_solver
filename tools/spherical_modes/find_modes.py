"""find_modes.py STAR l1,l2.. XMAX [scale] : every weakly damped or growing polar mode with 0<Re chi<XMAX, and winding-number counts.
env DEL half-width of the strip around the real axis (2e-5), X0 lower end, DX scan step"""
import sys,os,time,pickle,json,numpy as np
from background import Tab

import polar_modes as pm; from scipy.interpolate import CubicSpline
np.seterr(all='ignore')
name,ls,X=sys.argv[1],[int(x) for x in sys.argv[2].split(',')],float(sys.argv[3]); scale=float(sys.argv[4]) if len(sys.argv)>4 else 1.
DEL=float(os.environ.get('DEL','2e-5')); X0=float(os.environ.get('X0','.004')); tag=os.environ.get('TAG','')
b=pickle.load(open(name+'.pkl','rb')); os.makedirs('out',exist_ok=True)
DX=float(os.environ.get('DX',.03/b['Rw']))
class Lam:      # boundary log-derivatives along a horizontal line, splined
    def __init__(s,S,y,xa,xb):
        n=int(max(60,(xb-xa)/.004)); g=np.unique(np.concatenate([np.linspace(xa,xb,n),np.linspace(xa,min(xa+.05,xb),30),np.clip(1-b['w']+np.array([-3e-3,-1e-3,-3e-4,-1e-4,0,1e-4,3e-4,1e-3,3e-3]),xa,xb)])); s.y=y; s.f=CubicSpline(g,np.array([[q[0] for q in S.out(x+1j*y)] for x in g]))
    def __call__(s,x): return s.f(x)
def seg(F,p,q,fp,fq,depth=0):      # phase change, accepted only when the midpoint confirms it
    d=np.angle(fq/fp); m=(p+q)/2
    if abs(q-p)<1e-10: return d
    fm=F(m); d1,d2=np.angle(fm/fp),np.angle(fq/fm)
    if max(abs(d),abs(d1),abs(d2))<.8 and abs(d1+d2-d)<1e-6: return d
    return seg(F,p,m,fp,fm,depth+1)+seg(F,m,q,fm,fq,depth+1)
def wind(F,pts):
    f=[F(p) for p in pts]; return sum(seg(F,pts[i],pts[i+1],f[i],f[i+1]) for i in range(len(pts)-1))
for l in ls:
    t=time.time(); S=pm.Star(b,l,scale=scale); L0=Lam(S,0.,X0,X); xs=np.arange(X0,X+DX,DX); xs[-1]=X; modes=[]
    h=1e-3; TT=-np.angle(S.logdet(.5*X+.1j+h)[1]/S.logdet(.5*X+.1j-h)[1])/2/h     # mean phase rate, divided out: D exp(i chi TT)
    D0=lambda x:S.logdet(x,lam=L0(x))[1]*np.exp(1j*x*TT)
    q=[D0(x) for x in xs]
    for j in range(len(xs)-1):
        if abs(np.angle(q[j+1]/q[j]))<1.3: continue
        a,c,fa,fc=xs[j],xs[j+1],q[j],q[j+1]
        while c-a>1e-5*DX/.002:
            m=(a+c)/2; fm=D0(m)
            if abs(np.angle(fm/fa))>abs(np.angle(fc/fm)): c,fc=m,fm
            else: a,fa=m,fm
        z,_,d=S.refine((a+c)/2+0j)
        if not np.isfinite(z) or any(abs(z-m[0])<1e-9 for m in modes) or abs(z.real-(a+c)/2)>DX: continue
        try: c0,r,_=S.rate(z.real)
        except Exception: c0,r=np.nan,np.full(3,np.nan)
        modes.append((z,c0,*r,d))
    t1=time.time()-t; nar=np.array([m[1] for m in modes if abs(m[0].imag)<20*DEL] or [X0]); g=np.unique(np.concatenate([np.arange(X0,X,DX*3),[X],np.clip(np.concatenate([nar,(nar[1:]+nar[:-1])/2]),X0,X)]))
    Lu,Ld=Lam(S,DEL,X0,X),Lam(S,-DEL,X0,X); D=lambda z:S.logdet(z)[1]*np.exp(1j*z.real*TT)
    lo=wind(lambda x:S.logdet(x+1j*DEL,lam=Lu(x))[1]*np.exp(1j*x*TT),g); dn=wind(lambda x:S.logdet(x-1j*DEL,lam=Ld(x))[1]*np.exp(1j*x*TT),g)
    seglin=lambda p,q,n: wind(D,list(p+(q-p)*np.linspace(0,1,n)))
    strip=(dn+seglin(X-1j*DEL,X+1j*DEL,3)-lo+seglin(X0+1j*DEL,X0-1j*DEL,3))/2/np.pi
    # upper half-plane, using D(-conj z)=conj D up to a constant: contour X0 -> X -> X+iY -> iY -> down the imaginary axis -> X0
    Y=.4; ny=int(8+TT*Y/15); up=(lo+seglin(X+1j*DEL,X+1j*Y,ny)+seglin(X+1j*Y,1j*Y,int(8+X*25))+seglin(1j*Y,1j*X0,ny)+seglin(1j*X0,X0+1j*DEL,5))/2/np.pi
    nin=sum(abs(m[0].imag)<DEL for m in modes)
    out=dict(star=name,l=l,X0=X0,X=X,DEL=DEL,scale=scale,N=S.N,strip=strip,upper=up,found_in_strip=int(nin),modes=[[m[0].real,m[0].imag,m[1],*[float(v) for v in m[2:]]] for m in modes])
    json.dump(out,open('out/%s_l%d%s.json'%(name,l,tag),'w'))
    print('%s l=%d N=%d narrow modes %d, in strip %d counted %.3f; growing (Im>%.0e) counted %.3f; max Im %.2e; %.0f+%.0f s'%(name,l,S.N,len(modes),nin,strip,DEL,up,max([m[0].imag for m in modes]+[-1]),t1,time.time()-t-t1),flush=True)

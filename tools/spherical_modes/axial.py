"""axial modes: psi_** + (chi^2-V) psi=0, V=A(L/r^2-6m/r^3+8 pi U)>0. axial.py STAR X ls : narrow modes, rate = -T psi(Rm)^2/(2 int psi^2 dr*)"""
import os,sys,pickle,json,numpy as np,polar_modes as pm
from background import Tab
from background import pot
np.seterr(all='ignore'); n,X=sys.argv[1],float(sys.argv[2]); b=pickle.load(open(n+'.pkl','rb')); Rm=b['Ro']; res=[]
r=np.linspace(0,Rm,12001); h=r[1]; rr=np.concatenate([r,r[:-1]+h/2]); rr[0]=1e-9; m,nu,f,_=b['bg'](rr); U=pot(f*f,b['sig']**2)[0]; A=np.exp(2*nu); Bi=1-2*m/rr; w=1/np.sqrt(A*Bi)
def lamrw(S,c): S.out(c); return S.rwl
for l in [int(x) for x in sys.argv[3].split(',')]:
    L=l*(l+1); V=A*(L/rr**2-6*m/rr**3+8*np.pi*U); S=pm.Star.__new__(pm.Star); S.Rm,S.M0,S.l,S.L,S.w=Rm,b['M'],l,L,b['w']; S.set_zerilli()
    def integ(c):          # RK4 from deep inside the centrifugal barrier; psi, dpsi/dr*, int psi^2 dr*
        c=np.asarray(c,complex); i0=max(2,int((min(.12*l/(abs(c).max()*w[1]),Rm/6) if l<60 else .5*b['LR'][0])/h)); y=np.ones(len(c),complex); z=y*(l+1)/rr[i0]/w[i0]; N=0*y
        for i in range(i0,12000):
            a,mi,e=i,12001+i,i+1; qa,qm,qe=w[a]*(V[a]-c*c),w[mi]*(V[mi]-c*c),w[e]*(V[e]-c*c); wa,wm,we=w[a],w[mi],w[e]
            a1=wa*z;b1=qa*y;a2=wm*(z+h/2*b1);b2=qm*(y+h/2*a1);a3=wm*(z+h/2*b2);b3=qm*(y+h/2*a2);a4=we*(z+h*b3);b4=qe*(y+h*a3); N=N+h*wa*abs(y)**2
            y=y+h/6*(a1+2*a2+2*a3+a4); z=z+h/6*(b1+2*b2+2*b3+b4)
            if i%100==0: s=np.maximum(abs(y),abs(z)); y,z,N=y/s,z/s,N/s/s
        return y,z,N
    OM=float(os.environ.get('OM','0')); c=np.linspace(.96*l*OM,1.03*(l+.5)*OM,1500) if OM else np.arange(.003,X,.03/b['Rw']); la=np.array([lamrw(S,x)[0] for x in c]); y,z,N=integ(c); D=z-la*y; d=np.angle(D[1:]/D[:-1]); d-=np.median(d); j=np.where(abs(np.angle(np.exp(1j*d)))>1.2)[0]
    k=(c[j]+c[j+1])/2+0j
    # start: real-boundary roots by bisection of Re-condition, then complex Newton
    if not np.isfinite(D).all(): print("nan!")
    if len(k):
        lo,hi=c[j].copy(),c[j+1].copy(); G=lambda x:(lambda y,z,N:(z-np.array([lamrw(S,v)[0] for v in x]).real*y).real)(*integ(x)); gl=G(lo)
        for _ in range(9): mid=(lo+hi)/2; gm=G(mid); up=gm*gl>0; lo=np.where(up,mid,lo); hi=np.where(up,hi,mid)
        k=(lo+hi)/2+0j; e=1e-6; 
        for _ in range(6):
            kk=np.concatenate([k,k+e,k-e]); y,z,N=integ(kk); l_=np.array([lamrw(S,v)[0] for v in kk]); D=(z/y-l_).reshape(3,-1); st=D[0]/((D[1]-D[2])/2/e); st=np.where(abs(st)<5e-3,st,5e-3*st/abs(st)); k=k-st
            k=np.where(k.imag<-.02,k.real-.02j,k)
        y,z,N=integ(k.real); T=np.array([lamrw(S,v)[1] for v in k.real]); fl=-T*abs(y)**2/2/N
        for a,s_,f_ in zip(k,abs(st),fl):
            if s_<1e-8 and a.imag>-2e-3 and not any(abs(a-q[1])<1e-8 for q in res if q[0]==l): res.append((l,a,f_,s_))
    print(n,'l',l,'V>0' if V.min()>0 else 'V<0!',[(round(q[1].real,6),float('%.2e'%q[1].imag),float('%.2e'%q[2])) for q in res if q[0]==l][:8],flush=True)
json.dump([[q[0],q[1].real,q[1].imag,float(q[2]),float(q[3])] for q in res],open('out/ax_%s%s.json'%(n,os.environ.get('TAG','')),'w'))

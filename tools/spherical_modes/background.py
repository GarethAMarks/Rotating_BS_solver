"""Spherical solitonic boson stars in areal gauge, followed in the central lapse (regular through the maxima of radius and mass).
background.py NAME sigma_0 R_start lapse [tol] : solve one star and pickle it as NAME.pkl;   background.py family sigma_0 R_start dlnlapse lapse_stop : table.
sigma_0 and A0 are in the convention of arXiv:2504.17775; the solver's sigma and phi_max are smaller by sqrt(2). lapse is alpha at the centre with alpha^2 = 1-2M/r outside,
used as the family parameter; the first stars are found at fixed R_w, the radius where |Phi|^2 has half its false-vacuum value."""
import numpy as np, sys, pickle
from scipy.integrate import solve_bvp
PI4=4*np.pi
def pot(x,s2):
    b=1-2*x/s2; return x*b*b, b*b-4*x*b/s2, -8*b/s2+8*x/s2**2
def rhs(r,y,w,s2):          # y = m/r^3... kept simple: m,nu=ln alpha,f,fp
    m,nu,f,fp=y; rr=np.where(r>0,r,1.); B=1/(1-2*m/rr*(r>0)); A=np.exp(2*nu); U,U1,_=pot(f*f,s2)
    rho=w*w*f*f/A+fp*fp/B+U; p=rho-2*U; mr2=np.where(r>0,m/rr**2,0.)
    nup=B*(mr2+PI4*r*p); lap=B*(PI4*r*rho-mr2); src=B*(U1-w*w/A)*f
    fpp=np.where(r>0,-(2/rr+nup-lap)*fp+src,src/3)
    return np.array([PI4*r*r*rho,nup,fp,fpp])
def solve(Rw,sig,guess=None,tail=17.,tol=1e-9):
    s2=sig**2; Ro=Rw+tail
    def F(x,y,p): return np.vstack([Rw*rhs(Rw*x,y[:4],p[0],s2),tail*rhs(Rw+tail*x,y[4:],p[0],s2)])
    def bc(a,b,p):
        w=p[0]; m,nu,f,fp=b[4:]; B=1/(1-2*m/Ro); A=np.exp(2*nu)
        return np.array([a[0],a[1],a[3],*(b[:4]-a[4:]),b[2]-sig/2,fp+(np.sqrt(abs(B*(1-w*w/A)))+1/Ro)*f])
    if guess is None:
        x=np.linspace(0,1,400); r1,r2=Rw*x,Rw+tail*x; w=1/Rw**.5
        f=lambda r: sig/2**.5/np.sqrt(1+np.exp(2*(r-Rw)))
        def prof(r): e=1e-4; return np.array([PI4/3*np.minimum(r,Rw)**3*.3*sig**2*0,0*r,f(r),(f(r+e)-f(r-e))/2/e])
        x0,y0,w0=x,np.vstack([prof(r1),prof(r2)]),w
    else: x0,y0,w0=guess
    s=solve_bvp(F,bc,x0,y0,p=[w0],tol=tol,max_nodes=20000)
    if s.status: return None,(x0,y0,w0)
    m,nu,f,fp=s.y[4:,-1]; sh=.5*np.log(1-2*m/Ro)-nu; w=s.p[0]*np.exp(sh)
    def bg(r):
        r=np.asarray(r); i=r<=Rw; y=np.where(i,s.sol(np.clip(r/Rw,0,1))[:4],s.sol(np.clip((r-Rw)/tail,0,1))[4:]); y=y.copy(); y[1]+=sh; return y
    return dict(Rw=Rw,sig=sig,w=w,M=m,Ro=Ro,bg=bg,lapse=np.exp(sh),phic=s.y[2,0]),(s.x,s.y,s.p[0])
def lightrings(S):
    r=np.linspace(.5,S['Ro'],40001); m,nu,f,fp=S['bg'](r); B=1/(1-2*m/r); U,_,_=pot(f*f,S['sig']**2); p=S['w']**2*f*f/np.exp(2*nu)+fp*fp/B-U
    g=r*B*(m/r**2+PI4*r*p)-1; i=np.where(g[1:]*g[:-1]<0)[0]; return [r[j]-g[j]*(r[j+1]-r[j])/(g[j+1]-g[j]) for j in i]
def charge(S):
    from scipy.integrate import simpson
    r=np.linspace(1e-6,S['Ro'],20001); m,nu,f,fp=S['bg'](r); return simpson(PI4*r*r*2*S['w']*f*f/np.exp(nu)/np.sqrt(1-2*m/r),x=r)
def solveL(a,sig,guess,tail=17.,tol=1e-8,nmax=20000):
    s2=sig**2
    def F(x,y,p):
        R=p[1]; return np.vstack([R*rhs(R*x,y[:4],p[0],s2),tail*rhs(R+tail*x,y[4:],p[0],s2)])
    def bc(ya,b,p):
        w,R=p; Ro=R+tail; m,nu,f,fp=b[4:]; B=1/(1-2*m/Ro); A=np.exp(2*nu)
        return np.array([ya[0],ya[1],ya[3],*(b[:4]-ya[4:]),b[2]-sig/2,(fp+(np.sqrt(abs(B*(1-w*w/A)))+1/Ro)*f),.5*np.log(1-2*m/Ro)-nu-np.log(a)])
    x0,y0,p0=guess; s=solve_bvp(F,bc,x0,y0,p=p0,tol=tol,max_nodes=nmax)
    if s.status: return None,guess
    Rw=s.p[1]; Ro=Rw+tail; m,nu,f,fp=s.y[4:,-1]; sh=np.log(a)
    def bg(r):
        r=np.asarray(r,float); i=r<=Rw; y=np.where(i,s.sol(np.clip(r/Rw,0,1))[:4],s.sol(np.clip((r-Rw)/tail,0,1))[4:]).copy(); y[1]+=sh; return y
    return dict(Rw=Rw,sig=sig,w=s.p[0]*a,M=m,Ro=Ro,bg=bg,lapse=a,phic=s.y[2,0]),(s.x,s.y,s.p)
def path(s0,Rs,dl,stop,want=(),tolw=1e-10,verbose=True):
    """family table and the polished stars at the lapses in want"""
    sig=s0/2**.5; g=None
    for Rw in np.linspace(6,Rs,int(max(3,(Rs-6)/2)) ): S,g=solve(Rw,sig,g,tol=1e-6)
    g=(g[0],g[1],np.array([g[2],Rw])); la=np.log(S['lapse']); rows=[]; stars=[]; prev=None
    seq=sorted(set(list(np.arange(la,np.log(stop),-dl))+[np.log(x) for x in want]),reverse=True)
    for l in seq:
        S,g2=solveL(np.exp(l),sig,g,tol=1e-6)
        if S is None: print('fail at lapse',np.exp(l)); break
        g=g2
        if want and any(abs(np.exp(l)-x)<1e-12 for x in want):
            P,_=solveL(np.exp(l),sig,g,tol=tolw,nmax=200000); stars.append(P); S=P or S
        r=np.linspace(1,S['Ro'],3000); m=S['bg'](r)[0]; lr=lightrings(S); lr=(lr+[0,0])[:2]
        rows.append((S['Rw'],S['w'],S['M'],charge(S),S['phic']*2**.5,S['lapse'],(m/r).max(),*lr))
        if verbose: print('Rw %.3f w %.6f M %.5f Q %.4f A0 %.6f lapse %.4f C %.4f LR %.2f %.2f'%rows[-1],flush=True)
    return np.array(rows),stars
class Tab:
    def __init__(s,sol,Rw,tail,sh): s.a=(sol,Rw,tail,sh)
    def __call__(s,r):
        sol,Rw,tail,sh=s.a; r=np.asarray(r,float); y=np.where(r<=Rw,sol(np.clip(r/Rw,0,1))[:4],sol(np.clip((r-Rw)/tail,0,1))[4:]).copy(); y[1]+=sh; return y
np.seterr(all='ignore')
if __name__=='__main__' and sys.argv[1]=='family':
    R,_=path(*map(float,sys.argv[2:6])); np.savetxt('family_%s.dat'%sys.argv[2],R,header='Rw omega M Q A0 lapse maxC r_LRin r_LRout')
elif __name__=='__main__':
    import background
    n,s0,R0,a=sys.argv[1],*map(float,sys.argv[2:5]); R,st=background.path(s0,R0,.06,a,want=(a,),verbose=False,tolw=float((sys.argv+['1e-10'])[5])); b=st[0]
    g=b['bg']; c=dict(zip(g.__code__.co_freevars,[x.cell_contents for x in g.__closure__])); b['bg']=background.Tab(c['s'].sol,b['Rw'],c['tail'],c['sh'])
    b['LR']=background.lightrings(b); b['Q']=background.charge(b); b['C']=R[-1][6]; pickle.dump(b,open(n+'.pkl','wb'))
    print(n,'sigma_0',s0,'A0 %.6f w %.8f M %.6f Q %.4f C %.4f LR'%(b['phic']*2**.5,b['w'],b['M'],b['Q'],b['C']),b['LR'],flush=True)

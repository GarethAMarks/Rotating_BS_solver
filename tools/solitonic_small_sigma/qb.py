"""Spinning Q-balls: the sigma0 -> 0 limit of rotating solitonic boson stars (gravity off, phi = sigma0 f).
Background: lap f - m^2 f/(r sin)^2 + (w^2 - U'(f^2)) f = 0, U(x) = x (1-2x)^2.  Perturbation e^{i(m phi - w t)}(f + u e^{i(k phi - chi t)} + conj(v e^{..}))"""
import numpy as np, scipy.sparse as sps, scipy.sparse.linalg as sla
from scipy.special import gammaln
from numpy.polynomial.legendre import leggauss
def dU(x): b=1-2*x; return b*b-4*x*b
def ddU(x): b=1-2*x; return -8*b+8*x
def plm(m,ls,x):
    """orthonormal (on [-1,1]) associated Legendre functions"""
    out={}; s=np.sqrt(1-x*x); p=np.exp(.5*(np.log(2*m+1)-np.log(2)+gammaln(2*m+1))-m*np.log(2)-gammaln(m+1))*s**m; q=0*x; out[m]=p
    for l in range(m+1,max(ls)+1):
        a=np.sqrt((4*l*l-1)/(l*l-m*m)); c=np.sqrt(((l-1)**2-m*m)/(4*(l-1)**2-1)) if l>m+1 else 0
        p,q=a*(x*p-c*q),p; out[l]=p
    return np.array([out[l] for l in ls])
class Grid:
    def __init__(s,R,N,order=6,r0=None,theta=0.):
        s.N=N; s.h=R/(N+.5) if False else R/(N+1); s.r=s.h*np.arange(1,N+1); s.R=R; w={4:[-5/2,4/3,-1/12],6:[-49/18,3/2,-3/20,1/90],8:[-205/72,8/5,-1/5,8/315,-1/560]}[order]
        w1={4:[0,2/3,-1/12],6:[0,3/4,-3/20,1/60],8:[0,4/5,-1/5,4/105,-1/280]}[order]
        def mk(c,sg,par):
            M=sps.lil_matrix((N,N))
            for d,a in enumerate(c):
                for i in range(N):
                    for e in ({0} if d==0 else {d,-d}):
                        j=i+e; b=a*(sg if e<0 else 1)
                        if j<-1: M[i,-j-2]+=par*b           # reflection: point index j at r=(j+1)h
                        elif 0<=j<N: M[i,j]+=b
            return M.tocsr()
        s.D2={p:mk(w,1,p)/s.h**2 for p in (1,-1)}; s.D1={p:mk(w1,-1,p)/s.h for p in (1,-1)}
        s.r0=r0; s.th=theta
        if r0 is not None and theta:
            t=np.clip((s.r-r0)/(R-r0),0,None); s.gp=1+1j*theta*t**2*3; s.rc=s.r+1j*theta*(R-r0)*t**3; s.gpp=1j*theta*6*t/(R-r0)
        else: s.gp=np.ones(N); s.rc=s.r+0; s.gpp=np.zeros(N)
    def lap(s,l,conj=False):
        """radial operator on r*f_l"""
        p=(-1)**(l+1); gp,rc,gpp=(np.conj(z) for z in (s.gp,s.rc,s.gpp)) if conj else (s.gp,s.rc,s.gpp)
        return sps.diags(1/gp**2)@s.D2[p]-sps.diags(gpp/gp**3)@s.D1[p]-sps.diags(l*(l+1)/rc**2)
def background(m,w,G,nl,f0=None,its=60,fix=None,verbose=False):
    ls=[m+2*i for i in range(nl)]; x,wt=leggauss(4*nl+2*m); Y=plm(m,ls,x); N=G.N; L=sps.block_diag([G.lap(l) for l in ls],format='csr')
    perm=np.arange(nl*N).reshape(nl,N).T.ravel(); c=f0.copy()
    for it in range(its):
        F=np.einsum('ln,la->na',c,Y)/G.r[:,None]                                   # f at (r,angle)
        rhs=np.einsum('na,la,a->ln',(w*w-dU(F*F))*F,Y,wt)*G.r
        res=(L@c.ravel()).real+rhs.ravel()
        J=np.einsum('na,la,ka,a->nlk',w*w-dU(F*F)-2*F*F*ddU(F*F),Y,Y,wt)
        r_,l_,k_=np.meshgrid(np.arange(N),np.arange(nl),np.arange(nl),indexing='ij'); JM=sps.csr_matrix((J.ravel(),((l_*N+r_).ravel(),(k_*N+r_).ravel())),shape=(nl*N,)*2)
        A=(L.real+JM).tocsc()[perm][:,perm]; d=np.empty(nl*N); d[perm]=sla.splu(A.tocsc()).solve(-res[perm]); st=min(1,.5/np.abs(d/np.tile(G.r,nl)).max()); c=c+st*d.reshape(nl,N)
        if verbose: print(it,np.linalg.norm(res),np.abs(d).max())
        if np.abs(d).max()<1e-10: break
    return c,np.linalg.norm(res),ls
def charges(m,w,G,c,nl):
    ls=[m+2*i for i in range(nl)]; x,wt=leggauss(4*nl+2*m); Y=plm(m,ls,x); F=np.einsum('ln,la->na',c,Y)/G.r[:,None]
    I=lambda q: 2*np.pi*G.h*np.sum(q*G.r[:,None]**2*wt)
    i=np.unravel_index(np.argmax(np.abs(F)),F.shape); return dict(Q=2*w*I(F*F),fmax=abs(F).max(),rmax=G.r[i[0]])
def operator(m,k,w,G,c,nl,par,np_):
    """matrices A0,A1,A2 of (A0+chi A1+chi^2 A2)(u,v)=0; par=+1/-1 equatorial parity, np_ functions per component"""
    a,b=abs(m+k),abs(m-k); la=[a+2*i+(par<0) for i in range(np_)]; lb=[b+2*i+(par<0) for i in range(np_)]
    x,wt=leggauss(4*max(nl,np_)+2*(m+k)); ls=[m+2*i for i in range(nl)]; F=np.einsum('ln,la->na',c,plm(m,ls,x))/G.r[:,None]
    Ya,Yb=plm(a,la,x),plm(b,lb,x); N=G.N; X=F*F; V=dU(X)+X*ddU(X); W=X*ddU(X)
    def blk(q,A,B):
        J=np.einsum('na,la,ka,a->nlk',q,A,B,wt); r_,l_,k_=np.meshgrid(np.arange(N),np.arange(np_),np.arange(np_),indexing='ij'); return sps.csr_matrix((J.ravel(),((l_*N+r_).ravel(),(k_*N+r_).ravel())),shape=(np_*N,)*2)
    I=sps.identity(np_*N); Lu=sps.block_diag([G.lap(l) for l in la]); Lv=sps.block_diag([G.lap(l,True) for l in lb])
    A0=sps.bmat([[Lu+w*w*I-blk(V,Ya,Ya),-blk(W,Ya,Yb)],[-blk(W,Yb,Ya),Lv+w*w*I-blk(V,Yb,Yb)]]).tocsr()
    A1=sps.block_diag([2*w*I,-2*w*I]).tocsr(); A2=sps.identity(2*np_*N,format='csr')
    n=2*np_; p=np.arange(n*N).reshape(n,N).T.ravel(); return [M[p][:,p] for M in (A0,A1,A2)]
def modes(A,s0,nk=60,tol=1e-7):
    """one Arnoldi sweep of nk steps on the shift-inverted companion form, Ritz pairs with residuals"""
    A0,A1,A2=A; n=A0.shape[0]; lu=sla.splu((A0+s0*A1+s0**2*A2).tocsc().astype(complex)); rng=np.random.default_rng(1)
    V=np.zeros((2*n,nk+1),complex,order='F'); H=np.zeros((nk+1,nk),complex); z=rng.normal(size=2*n)+1j*rng.normal(size=2*n); V[:,0]=z/np.linalg.norm(z)
    for j in range(nk):
        a,b=V[:n,j],V[n:,j]; x=-lu.solve(A1@a+s0*(A2@a)+A2@b); y=np.concatenate([x,a+s0*x])
        for _ in range(2): h=V[:,:j+1].conj().T@y; y=y-V[:,:j+1]@h; H[:j+1,j]+=h
        H[j+1,j]=np.linalg.norm(y); V[:,j+1]=y/H[j+1,j]
    mu,Z=np.linalg.eig(H[:nk]); chi=s0+1/mu; X=V[:n,:nk]@Z; X/=np.linalg.norm(X,axis=0)
    res=np.linalg.norm(A0@X+(A1@X)*chi+(A2@X)*chi**2,axis=0); return chi,X,res

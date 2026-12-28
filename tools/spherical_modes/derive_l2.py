"""Polar perturbations (Regge-Wheeler gauge, l>=2) of a spherical boson star as a first-order radial system; writes polar_rhs_l2.py.
ds^2=-A dt^2+B dr^2+r^2 dO^2, Phi=phi(r)e^{-i w t}; h=[A H0, H1, B H2, r^2 K] Y e^{-i chi t}, dPhi=p Y e^{-i(w+chi)t}, dPhi*=q Y e^{+i(w-chi)t}; H1 = -i chi*r*J... kept real."""
import sympy as sp, sys
t,r,th,ph=sp.symbols('t r th ph'); chi,w,L,eps,k8=sp.symbols('chi w L eps k8')  # L=l(l+1), k8=8 pi
A,B,f=[sp.Function(n)(r) for n in ('A','B','f')]
H0,H,H2,K,p,q=[sp.Function(n)(r) for n in ('H0','H','H2','K','p','q')]
Y=sp.Function('Y')(th); E=sp.exp(-sp.I*chi*t)
U,U1,U2=sp.symbols('U U1 U2')     # potential and derivatives wrt |Phi|^2
X=[t,r,th,ph]; g0=sp.diag(-A,B,r**2,r**2*sp.sin(th)**2); gi=g0.inv()
h=sp.zeros(4); h[0,0]=A*H0*Y*E; h[0,1]=h[1,0]=-sp.I*chi*H*Y*E; h[1,1]=B*H2*Y*E; h[2,2]=r**2*K*Y*E; h[3,3]=h[2,2]*sp.sin(th)**2
G0=[[[sum(gi[a,d]*(sp.diff(g0[d,b],X[c])+sp.diff(g0[d,c],X[b])-sp.diff(g0[b,c],X[d])) for d in range(4))/2 for c in range(4)] for b in range(4)] for a in range(4)]
R4=range(4)
def cov(T):  # T_ab;c
    return [[[sp.diff(T[a,b],X[c])-sum(G0[d][a][c]*T[d,b]+G0[d][b][c]*T[a,d] for d in R4) for c in R4] for b in R4] for a in R4]
Dh=cov(h)
C=[[[sp.expand(gi[a,a]*(Dh[a][b][c]+Dh[a][c][b]-Dh[b][c][a])/2) for c in R4] for b in R4] for a in R4]
def ric(b,c):
    s=0
    for a in R4:
        s+=sp.diff(C[a][b][c],X[a])-sp.diff(C[a][a][b],X[c])
        for d in R4:
            s+=G0[a][a][d]*C[d][b][c]-G0[d][a][b]*C[a][d][c]-G0[d][a][c]*C[a][b][d]
            s-= -G0[d][b][c]*C[a][a][d]
    return s
P0=f*sp.exp(-sp.I*w*t); Q0=f*sp.exp(sp.I*w*t); dP=p*Y*E*sp.exp(-sp.I*w*t); dQ=q*Y*E*sp.exp(sp.I*w*t)
dn=f*(p+q)*Y*E
def src(a,b):
    d=sp.diff
    return d(dQ,X[a])*d(P0,X[b])+d(Q0,X[a])*d(dP,X[b])+d(dQ,X[b])*d(P0,X[a])+d(Q0,X[b])*d(dP,X[a])+h[a,b]*U+g0[a,b]*U1*dn
Yt=sp.diff(Y,th); Ys=-sp.cos(th)/sp.sin(th)*Yt-L*Y
def red(e):
    e=sp.expand(e/E); e=e.subs(sp.diff(Y,th,3),sp.diff(Ys,th)).subs(sp.diff(Y,th,2),Ys); return sp.expand(sp.simplify(sp.expand(e)))
eq={}
for (a,b) in [(0,0),(0,1),(0,2),(1,1),(1,2),(2,2),(3,3)]:
    eq[a,b]=red(ric(a,b)-k8*src(a,b))
y,yt=sp.symbols('y yt')
tr=lambda e: e.subs(Yt,yt).subs(Y,y)
diff=sp.simplify(tr(eq[2,2])-tr(eq[3,3])/sp.sin(th)**2); print('22-33:',sp.factor(diff))
plus=sp.simplify((tr(eq[2,2])+tr(eq[3,3])/sp.sin(th)**2)/2/y)
R={'tt':sp.simplify(tr(eq[0,0])/y),'tr':sp.simplify(tr(eq[0,1])/y),'tth':sp.simplify(tr(eq[0,2])/yt),'rr':sp.simplify(tr(eq[1,1])/y),'rth':sp.simplify(tr(eq[1,2])/yt),'ang':plus}
# Klein-Gordon: box(Phi)-U1 Phi, varied
def kg(F0,dF,sg):
    d0=[sp.diff(F0,x) for x in X]; dd=[sp.diff(dF,x) for x in X]
    s=0
    for a in R4:
        s+=gi[a,a]*(sp.diff(dd[a],X[a])-sum(G0[c][a][a]*dd[c] for c in R4)-sum(C[c][a][a]*d0[c] for c in R4))
        for b in R4:
            s-=gi[a,a]*gi[b,b]*h[a,b]*(sp.diff(d0[a],X[b])-sum(G0[c][a][b]*d0[c] for c in R4))
    s-=U1*dF+U2*dn*F0
    return tr(red(s/sp.exp(sg*sp.I*w*t)))/y
R['p']=sp.simplify(kg(P0,dP,-1)); R['q']=sp.simplify(kg(Q0,dQ,1))
# background
D=sp.diff
sub={}
nu,la=sp.symbols('nu la')  # nu=A'/(2A), la=B'/(2B)
fp=sp.symbols('fp')
rho=w**2*f**2/A+fp**2/B+U; pr=w**2*f**2/A+fp**2/B-U
nuv=(B-1)/(2*r)+k8/2*r*B*pr; lav=-(B-1)/(2*r)+k8/2*r*B*rho
fpp=-(2/r+nu-la)*fp+B*(U1-w**2/A)*f
def bg(e):
    U_f=2*f*fp*U1
    nup=sp.diff(nuv,r)
    e=e.subs(sp.Derivative(f,(r,2)),fpp)
    # second derivatives of A,B
    Ap,Bp=2*nu*A,2*la*B
    def tot(x): # d/dr of explicit nuv
        x=x
        return sp.diff(x.subs({A:sp.Symbol('A_'),B:sp.Symbol('B_'),f:sp.Symbol('f_')}),r).subs({sp.Symbol('A_'):A,sp.Symbol('B_'):B,sp.Symbol('f_'):f})+sum(sp.diff(x.subs({A:sp.Symbol('A_'),B:sp.Symbol('B_'),f:sp.Symbol('f_')}),sp.Symbol(s)).subs({sp.Symbol('A_'):A,sp.Symbol('B_'):B,sp.Symbol('f_'):f})*v for s,v in (('A_',Ap),('B_',Bp),('f_',fp)))+sp.diff(x,fp)*fpp+sp.diff(x,U)*U_f
    App=2*tot(nuv)*A+4*nu**2*A; Bpp=2*tot(lav)*B+4*la**2*B
    e=e.subs(D(A,r,2),App).subs(D(B,r,2),Bpp).subs(D(A,r),Ap).subs(D(B,r),Bp).subs(D(f,r),fp)
    return e.subs({nu:nuv,la:lav})
for n in R: R[n]=bg(sp.expand(R[n].subs(H2,H0).doit()))
s=sp.symbols
v={H0:s('h0'),H:s('h'),K:s('k'),p:s('P'),q:s('Q')}
names={}
for F,n in ((H0,'h0'),(H,'h'),(K,'k'),(p,'P'),(q,'Q')):
    names[D(F,r)]=s(n+'1'); names[D(F,r,2)]=s(n+'2')
def al(e):
    e=e.subs({D(F,r,2):names[D(F,r,2)] for F in v}); e=e.subs({D(F,r):names[D(F,r)] for F in v}); return e.subs(v)
for n in R: R[n]=sp.expand(al(R[n]))
h0,hh,k,P,Q=v.values(); h01,h1,k1,P1,Q1=s('h01 h1 k1 P1 Q1')
s1=sp.solve([R['tth'],R['rth'],R['tr']],[h1,h01,k1],dict=True)[0]
# algebraic relation: G_rr has no second derivatives: combine rr, tt, ang
Grr=R['rr']-B*(-R['tt']/A+R['rr']/B+2*R['ang']/r**2)/2
alg=sp.simplify(sp.expand(Grr.subs(s1))); alg=sp.together(alg); num=sp.expand(sp.numer(alg)); print('alg has 2nd derivs:',[x for x in ('h02','k2','h2') if num.has(s(x))])
h0s=sp.simplify(sp.solve(num,h0)[0]); print('H0 denominator:',sp.factor(sp.denom(sp.together(h0s))))
P2=sp.solve(R['p'].subs(s1),s('P2'))[0]; Q2=sp.solve(R['q'].subs(s1),s('Q2'))[0]
Y6=[hh,k,P,P1,Q,Q1]; rhs=[s1[h1],s1[k1],P1,P2,Q1,Q2]
As,Bs,fs=s('A B f')
out=[]
h0l=[sp.simplify(sp.expand(h0s).coeff(x) if False else sp.diff(h0s,x)) for x in Y6]
for i,e in enumerate(rhs):
    e=sp.expand(e); c0=sp.diff(e,h0)
    for j,x in enumerate(Y6):
        out.append(('M[...,%d,%d]'%(i,j),sp.simplify((sp.diff(e,x))),sp.simplify(c0)))
rep=lambda e: e.subs({A:As,B:Bs,f:fs})
c0=[sp.simplify(sp.diff(sp.expand(e),h0)) for e in rhs]
ex=[rep(x) for x in h0l]+[rep(x) for x in c0]+[rep(o[1]) for o in out]
chk=R['rr'],R['tt'],R['ang']
rs,cs=sp.cse(ex,symbols=sp.numbered_symbols('z'))
with open('polar_rhs_l2.py','w') as F:
    F.write('import numpy as np\n# generated by derive_l2.py: y=(h,k,p,p\',q,q\'), H1=-i chi h; returns y\'=M y and H0=c.y\n')
    F.write('def coef2(r,A,B,f,fp,U,U1,U2,w,L,chi,k8=8*np.pi):\n')
    for a,b in rs: F.write('    %s=%s\n'%(a,sp.pycode(b)))
    F.write('    n=np.shape(r); h0=np.zeros(n+(6,),complex); c=np.zeros(n+(6,),complex); M=np.zeros(n+(6,6),complex)\n')
    for j in range(6): F.write('    h0[...,%d]=%s\n'%(j,sp.pycode(cs[j]))); 
    for j in range(6): F.write('    c[...,%d]=%s\n'%(j,sp.pycode(cs[6+j])))
    for i in range(6):
        for j in range(6): F.write('    M[...,%d,%d]=%s\n'%(i,j,sp.pycode(cs[12+6*i+j])))
    F.write('    return M+c[...,:,None]*h0[...,None,:],h0\n')
import pickle; pickle.dump({n:sp.srepr(R[n]) for n in R},open('eqs.pkl','wb'))
print('done')

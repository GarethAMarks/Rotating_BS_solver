"""l=0 and l=1 systems (5x5). l=1: K=0 gauge, y=(h,p,p',q,q'), H1=-i chi h; l=0: H1=K=0, y=(H0,p,p',q,q'). Writes polar_rhs_l0.py"""
import re,sympy as sp
SRC=open('derive_l2.py').read(); i=SRC.index("diff=sp.simplify(tr(eq[2,2])"); exec(SRC[:i])
Kz={K:sp.Integer(0)}
def go(lval):
    global eqs
    R={'tt':tr(eq[0,0])/y,'tr':tr(eq[0,1])/y,'rr':tr(eq[1,1])/y,'ang':(tr(eq[2,2])+tr(eq[3,3])/sp.sin(th)**2)/2/y}
    if lval: R['tth']=tr(eq[0,2])/yt; R['rth']=tr(eq[1,2])/yt
    z=dict(Kz); 
    if lval==0: z[H]=sp.Integer(0)
    LL=lval*(lval+1)
    for (n,F0,dF,sg) in (('p',P0,dP,-1),('q',Q0,dQ,1)): R[n]=kgx(F0,dF,sg)
    R={n:e.subs(z).doit().subs(L,LL) for n,e in R.items()}
    return {n:sp.expand(sp.simplify(e)) for n,e in R.items()}
j=SRC.index("# Klein-Gordon"); k_=SRC.index("R['p']=sp.simplify(kg"); exec(SRC[j:k_].replace("def kg(","def kgx("))
j=SRC.index("# background"); k_=SRC.index("for n in R: R[n]=bg("); exec(SRC[j:k_])
s=sp.symbols; F5=(H0,H,H2,p,q); nm=('h0','h','hh','P','Q'); v=dict(zip(F5,[s(n) for n in nm]))
def al(e):
    e=e.subs({sp.diff(F,r,2):s(n+'2') for F,n in zip(F5,nm)}); e=e.subs({sp.diff(F,r):s(n+'1') for F,n in zip(F5,nm)}); return e.subs(v)
As,Bs,fs=s('A B f'); rep=lambda e:e.subs({A:As,B:Bs,f:fs})
out=open('polar_rhs_l0.py','w'); out.write('import numpy as np\n')
for lval in (0,):
    R={n:sp.expand(al(bg(e))) for n,e in go(lval).items()}
    # mixed components of the Einstein tensor
    Rs=-R['tt']/A+R['rr']/B+2*R['ang']/r**2; Gtt=sp.expand(sp.simplify(R['tt']+A*Rs/2)); Grr=sp.expand(sp.simplify(R['rr']-B*Rs/2))
    print(lval,'Gtt 2nd',[x for x in ('h02','hh2','h2','h01','h1','hh1') if Gtt.has(s(x))],'Grr',[x for x in ('h02','hh2','h2','h01','h1','hh1') if Grr.has(s(x))],'tr',[x for x in ('h01','h1','hh1','h0','h','hh') if R['tr'].has(s(x))],flush=True)
    P1,Q1=s('P1 Q1')
    if lval==0:
        S0=sp.solve(R['tr'],s('hh'))[0]; hh1=sp.solve(Gtt,s('hh1'))[0]; h01=sp.solve(Grr,s('h01'))[0]
        sub=lambda e: e.subs({s('hh1'):hh1,s('h01'):h01}).subs(s('hh'),S0); YV=[s('h0'),s('P'),P1,s('Q'),Q1]; rhs=[sub(h01),P1,None,Q1,None]
    else:
        S0=sp.solve(R['tr'],s('hh'))[0]; h1=sp.solve(R['tth'],s('h1'))[0]; h01=sp.solve(R['rth'],s('h01'))[0]; hh1=sp.solve(Gtt,s('hh1'))[0]
        e=sp.expand(Grr.subs(s('h01'),h01).subs(s('h1'),h1).subs(s('hh'),S0)); h0s=sp.solve(e,s('h0'))[0]
        sub=lambda e: e.subs({s('hh1'):hh1,s('h01'):h01,s('h1'):h1}).subs(s('h1'),h1).subs(s('hh'),S0).subs(s('h0'),h0s); YV=[s('h'),s('P'),P1,s('Q'),Q1]; rhs=[sub(h1),P1,None,Q1,None]
    for ii,n in ((2,'p'),(4,'q')): rhs[ii]=sub(sp.solve(R[n],s('PQ'[n=='q']+'2'))[0])
    M=[rep(sp.diff(e,x)) for e in rhs for x in YV]; rs,cs=sp.cse(M,symbols=sp.numbered_symbols('z'))
    out.write('def coef%d(r,A,B,f,fp,U,U1,U2,w,L,chi,k8=8*np.pi):\n'%lval)
    for a,b in rs: out.write('    %s=%s\n'%(a,sp.pycode(b)))
    out.write('    M=np.zeros(np.shape(r)+(5,5),complex)\n'); 
    for i_ in range(5):
        for j_ in range(5): out.write('    M[...,%d,%d]=%s\n'%(i_,j_,sp.pycode(cs[5*i_+j_])))
    out.write('    return M\n'); out.flush()

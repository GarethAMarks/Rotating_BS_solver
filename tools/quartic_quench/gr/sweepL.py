"""sweepL.py NAME bg.dat klist parities GRIDTAG : all modes near SHIFT (one factorisation, NK Arnoldi steps, refined solves), appended to OUT/<GRIDTAG>.csv.
env LMAX (truncated angular basis, m+k+16 or more, with NTH = LMAX/2+4; 0: square collocation) LAM NS NTH RMAX BSTR SHIFT NK REF(iterative refinement of the LU, 5) EN(1: canonical energy and flux) RESMAX. Sectors already in the file are skipped."""
import sys,os,time
_t=os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','..'); sys.path[:0]=[_t+'/open_problems_1223',_t]
from follow import *
import canonical_energy as ce, krylov
from zpardiso import ZPardiso
import fastmat; fastmat.install()
krylov.ZPardiso=lambda M,iterative_refinement=1,**kw: ZPardiso(M,iterative_refinement=int(E("REF","1")),**kw)
name,bg=sys.argv[1:3]; ks=[int(x) for x in sys.argv[3].split(',')]; pars=sys.argv[4]; tag=sys.argv[5]
G=SpectralGrid(Ns=int(E('NS')),Nth=int(E('NTH')),R=float(E('RMAX','110')),b=float(E('BSTR','3')),order=6); s0=complex(E('SHIFT','-0.015+0.002j')); nk=int(E('NK','100')); RM=float(E('RESMAX','1e-3'))
fn='%s/%s_%s.csv'%(E('OUT','conv'),name,tag); H='star,k,parity,grid,Ns,Nth,Rmax,b,chi_re,chi_im,residual,matter,gauge_viol,E_sign,im_from_flux\n'
done=set()
if os.path.exists(fn): done={tuple(l.split(',')[1:3]) for l in open(fn)}
else: open(fn,'w').write(H)
import scipy.sparse as sps
def project(P,A,Lmax):
    """Truncated angular basis: every unknown keeps its associated Legendre functions with l <= Lmax, and the equations (combined to the same
    helicity components as the unknowns) are projected on the same functions with the Nth uniform nodes as quadrature, so Nth > number of
    functions. Removes the near-singularity of square collocation at large |n| = m+k. Returns the reduced matrices and the lift to P's vectors."""
    n,Nt,nu=G.n,G.Nth,P.nu; M=np.zeros((nu,nu),complex)
    for B in range(nu):
        for (Bw,al,q) in P.reg_map[B]: M[B,Bw]+=al
    Mi=sps.kron(sps.csr_matrix(np.linalg.inv(M)),sps.identity(n),format='csr'); Rb,Cb=[],[]
    for B in range(nu):
        ls,Y=G.basis(P.w_n[B],P.w_pe[B]); c=int((ls<=Lmax).sum()); Q=np.linalg.qr(Y[0][:,:c])[0]; I=sps.identity(G.Ns)
        Rb.append(sps.kron(I,sps.csr_matrix(Q.T),format='csr')); Cb.append(sps.kron(I,sps.csr_matrix(np.eye(Nt)[:,:c]),format='csr'))
    L=sps.block_diag(Rb,format='csr')@Mi; C=sps.block_diag(Cb,format='csr')
    out=(np.arange(n)//Nt==G.Ns-1); oc=np.tile(out,nu); keep=np.asarray(C.T@oc.astype(float))>0.5   # outer-boundary rows act on the coefficients of W: select, do not project
    D0,D1=sps.diags((~oc).astype(float)),sps.diags(oc.astype(float)); K0,K1=sps.diags((~keep).astype(float)),sps.diags(keep.astype(float)); L=K0@L@D0+K1@C.T@D1
    return tuple((L@a.tocsr()@C).tocsr() for a in A),C
def clean(P,W,s):
    """Drop the angular coefficients with l > Lmax, Lmax chosen to minimise the gauge violation. Collocation at uniform angles is nearly
    singular for large |n| = m+k, l >~ 1.5 Nth, which adds a sawtooth near the equator to the eigenvector (not to chi) and spoils its energy."""
    n,Nt=G.n,G.Nth; nm=int(max(abs(P.w_n))); L=[np.repeat(G.basis(P.w_n[B],P.w_pe[B])[0][None],G.Ns,0).ravel() for B in range(len(W)//n)]; L=np.concatenate(L)
    U0=P.to_physical(W); g0=gauge_violation(P,U0,s,rmax=60); b=(g0,U0)
    for Lm in range(nm+6,2*Nt+4,2):
        U=P.to_physical(np.where(L>Lm,0,W)); g=gauge_violation(P,U,s,rmax=60)
        if g<.5*g0 and g<b[0]: b=(g,U)
    return b[1]
for k in ks:
    for p in pars:
        if (str(k),p) in done: continue
        os.environ['EQ']='1' if p=='e' else '-1'; t=time.time(); P,A=load(bg,G,k); C=None; LM=int(E('LMAX','0'))
        if LM: A,C=project(P,A,LM)
        S=Shifted(*A,s0); q=S.pairs(nk=nk,loose=True); del S; L=[]
        for s,W,res in q:
            if res>RM: continue
            if C is not None: W=C@W
            U=clean(P,W,s) if E('FILT','1')=='1' and C is None else P.to_physical(W); mt=np.linalg.norm(U[10*G.n:])/np.linalg.norm(U); gv=gauge_violation(P,U,s,rmax=60); es,fl=0,float('nan')
            if E('EN')=='1' and abs(s.imag)<3e-3 and mt<1.1:
                m=ce.Mode(P,U,s); r,Ng,Fg,Nm,Fm=ce.profile(P,m.conj(),m); i=np.argmin(abs(r-float(E('RAD','75')))); N=(Ng+Nm).real[i]; es=-int(np.sign(s.real*N)); fl=-(Fg+Fm).real[i]/N/2
            L.append('%s,%d,%s,%s,%d,%d,%g,%g,%.9f,%.4e,%.1e,%.3f,%.1e,%d,%.4e\n'%(name,k,p,tag,G.Ns,G.Nth,G.R,G.b,s.real,s.imag,res,mt,gv,es,fl))
        L.sort(key=lambda l:float(l.split(',')[8])); open(fn,'a').write(''.join(L)); c=[l.split(',') for l in L]; g=[x for x in c if float(x[9])>2e-5]
        print(name,'k%d%s'%(k,p),tag,len(L),'modes res<%g'%RM,'(%d <1e-7)'%sum(float(x[10])<1e-7 for x in c),'real-ish Re %.3f..%.3f'%(min([float(x[8]) for x in c if abs(float(x[9]))<3e-3]+[0]),max([float(x[8]) for x in c if abs(float(x[9]))<3e-3]+[0])),'Im>2e-5:',[(x[8],x[9],x[10]) for x in g],'%.0fs'%(time.time()-t),flush=True)

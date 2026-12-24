"""smap.py TAG SHIFTS prof1 prof2 ... : all k=0 even modes near the shifts for down-leg profiles of the mini m=1 family (300x41 stars).
env NS NTH RMAX BSTR NK. Saves chi, residual, gauge violation and eigenvectors (physical, all 12 fields) to out/TAG_<prof>.npz, prints l content of the scalar perturbation."""
import sys,os,time,re,numpy as np
T='/home/user/rotating_bs_solver/tools'; sys.path[:0]=[T+'/open_problems_1223',T]
from follow import *
E=os.environ.get; tag=sys.argv[1]; sh=[complex(x) for x in sys.argv[2].split(',')]; os.environ['EQ']='1'
G=SpectralGrid(Ns=int(E('NS','120')),Nth=int(E('NTH','12')),R=float(E('RMAX','60')),b=float(E('BSTR','5')),order=int(E('ORD','6'))); n=G.n
rr=G.r.reshape(G.Ns,G.Nth); th=G.th.reshape(G.Ns,G.Nth)[0]; w=(G.r**2*G.drds(np.repeat(G.s,G.Nth))).reshape(G.Ns,G.Nth)*np.sin(th)
from scipy.special import lpmv
Y=np.array([lpmv(1,l,np.cos(th)) for l in (1,3,5,7,9)]).T   # even sector of P^1_l
def content(f):
    c=np.linalg.lstsq(Y,f.T,rcond=None)[0]; p=np.array([(abs(c[i])**2*(w/np.sin(th))[:,0]).sum()*(2*l*(l+1)/(2*l+1)) for i,l in enumerate((1,3,5,7,9))]); return p/p.sum(),c
def nth(U):   # theta nodes of the density perturbation at the radius of its peak
    dr=(P.bg['phi']*(U[10*n:11*n]+U[11*n:12*n])).reshape(G.Ns,G.Nth); i,j=np.unravel_index(abs(dr).argmax(),dr.shape); v=(dr[i]*np.exp(-1j*np.angle(dr[i,j]))).real; v=v[abs(v)>.05*abs(v).max()]; return int((np.diff(np.sign(v))!=0).sum()),rr[i,0]
if __name__=='__main__':
  for a in sys.argv[3:]:
    bg=a if a.endswith('.dat') else '/home/user/work/m1hr/down/profiles/bs2d_%05d.dat'%int(a); t=time.time(); P,A=load(bg,G,0); om=omega_of(bg); Q=[]; Dc=None
    if E('DROP'):
        import spectral_trunc; A,Rt=spectral_trunc.truncate(P,A,int(E('DROP')))
    if E('EQUIL','1')=='1':
        import scipy.sparse as sps; Dc=np.ones(A[0].shape[0]); M=abs(A[0])+.05*abs(A[1])+.0025*abs(A[2])
        for _ in range(4):
            c=np.sqrt(np.asarray(M.max(0).todense()).ravel()); r=np.sqrt(np.asarray(M.max(1).todense()).ravel()); r[r==0]=1; c[c==0]=1
            Dc=Dc/c; M=sps.diags(1/r)@M@sps.diags(1/c); A=[sps.diags(1/r)@a@sps.diags(1/c) for a in A]
        print('# equilibrated, col scale range %.0e'%(Dc.max()/Dc.min()),flush=True)
    for s0 in sh:
        S=Shifted(*A,s0)
        for s,W,res in S.pairs(nk=int(E('NK','45')),loose=True):
            if res<1e-6 and abs(s-s0)<float(E('DMAX','.06')) and not any(abs(s-q[0])<1e-7 for q in Q): Q.append((s,W,res))
        print('# solve residual %.0e'%S.solve_residual,flush=True); del S
    if Dc is not None: Q=[(s,Dc*W,r) for s,W,r in Q]
    if E('DROP'): Q=[(s,Rt@W,r) for s,W,r in Q]
    Q.sort(key=lambda q:q[0].real); V=[]; print('## %s w %.6f 1-w %.4f  %.0fs'%(a,om,1-om,time.time()-t),flush=True); inf=[]
    for s,W,res in Q:
        U=P.to_physical(W); gv=gauge_violation(P,U,s,rmax=40); p,_=content((.5*(U[10*n:11*n]+U[11*n:12*n])).reshape(G.Ns,G.Nth)); d=(abs(U[10*n:11*n])**2+abs(U[11*n:12*n])**2).reshape(G.Ns,G.Nth)*w; fin=d[rr[:,0]<12].sum()/d.sum(); k,rp=nth(U); V.append(U.astype(np.complex64)); inf.append((k,rp,fin,gv,*p))
        print('  chi %.6f %+.6fi res %.0e gv %.0e fin %.2f nth %d rp %.1f l1..9 %s'%(s.real,s.imag,res,gv,fin,k,rp,' '.join('%.2f'%x for x in p)),flush=True)
    np.savez('out/%s_%s.npz'%(tag,re.sub(r'\W','_',a[-12:]) if a.endswith('.dat') else '%03d'%int(a)),chi=[q[0] for q in Q],U=np.array(V),info=np.array(inf),omega=om,r=G.r,th=G.th,phi=P.bg['phi'])

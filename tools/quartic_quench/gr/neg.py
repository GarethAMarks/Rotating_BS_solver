"""neg.py NAME bg.dat klist parities shift[,shift..] : converged modes with |Im chi| < IMMAX (default .008), sign of the canonical energy E = Re(chi) N(R0),
and the growth rate implied by the flux, -F/(2N), at R0 (env RAD, default 45). Appends to out/neg.csv"""
import sys,os
import sys,os; _t=os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','..'); sys.path[:0]=[os.path.join(_t,'open_problems_1223'),_t]
from follow import *
import canonical_energy as ce
name,bg=sys.argv[1:3]; ks=[int(x) for x in sys.argv[3].split(',')]; pars=sys.argv[4]; sh=[complex(x) for x in sys.argv[5].split(',')]
G=SpectralGrid(Ns=int(E('NS')),Nth=int(E('NTH')),R=float(E('RMAX')),b=float(E('BSTR')),order=6); R0=float(E('RAD','45')); fn='out/neg.csv'
if not os.path.exists(fn): open(fn,'w').write('star,k,parity,Ns,Nth,Rmax,b,chi_re,chi_im,residual,gauge_viol,E_sign,im_from_flux\n')
for k in ks:
    for p in pars:
        os.environ['EQ']='1' if p=='e' else '-1'; P,A=load(bg,G,k); done=[]
        for s0 in sh:
            S=Shifted(*A,s0)
            for s,W,res in S.pairs(nk=int(E('NK','60')),loose=True):
                if res>float(E('RESMAX','3e-5')) or abs(s.imag)>float(E('IMMAX','.008')) or (k==1 and abs(s)<2.5e-3) or any(abs(s-d)<2e-6 for d in done): continue
                U=P.to_physical(W); gv=gauge_violation(P,U,s,rmax=30)
                if gv>1e-2: continue
                done.append(s); m=ce.Mode(P,U,s); r,Ng,Fg,Nm,Fm=ce.profile(P,m.conj(),m); i=np.argmin(abs(r-R0)); N=(Ng+Nm).real[i]; F=(Fg+Fm).real[i]
                open(fn,'a').write('%s,%d,%s,%d,%d,%g,%g,%.8f,%.3e,%.0e,%.1e,%d,%.3e\n'%(name,k,p,G.Ns,G.Nth,G.R,G.b,s.real,s.imag,res,gv,np.sign(s.real*N),-F/N/2))
                print(name,'k%d%s %+.6f %+.2ei res %.0e gv %.0e E%s im_flux %+.2e'%(k,p,s.real,s.imag,res,gv,'+' if s.real*N>0 else '-',-F/N/2),flush=True)
            del S

"""wsweep.py TAG bg.dat l k parity [target ...] : modes of one diffuse star near the Newtonian frequencies.
targets: chi/(1-omega) in the scalar/Proca sign convention (Dirac: Re is flipped here, both ways). All pairs with residual < RES that one factorisation
gives are stored in OUT/TAG.csv as chi/(1-omega). Grid from omega: R = RF/sqrt(1-omega); env NS BSTR RF LMAX NK."""
import os, sys, time
T='/home/user/rotating_bs_solver/tools'; sys.path[:0]=[T+'/k0_dense',T+'/open_problems_1223',T]
E=os.environ.get
tag,bg,l,k,par=sys.argv[1],sys.argv[2],int(sys.argv[3]),int(sys.argv[4]),int(sys.argv[5]); tg=[complex(x) for x in sys.argv[6:]]
os.environ['EQ']='-1' if par else '1'; LM=int(E('LMAX',str(l+k+10))); os.environ['LMAX']=str(LM)
if E('SQ')=='1': os.environ['LMAX']='0'
import followL; F=followL.follow; import numpy as np
hdr=open(bg).readline(); mat=hdr.split('matter=')[1].split()[0]; sg=-1 if mat=='dirac' else 1
w=F.omega_of(bg); e=1-w; R=float(E('RF','40'))/e**.5
G=F.SpectralGrid(Ns=int(E('NS','110')),Nth=int(E('NTH',str(LM//2+4))),R=R,b=float(E('BSTR','4.5')),order=6)
t0=time.time(); P,A=F.load(bg,G,k); fn='%s/%s.csv'%(E('OUT','modes'),tag)
new=not os.path.exists(fn); f=open(fn,'a')
if new: f.write('matter,m,l,omega,k,parity,target_re,target_im,re,im,residual,gauge_viol,Ns,Nth,LMAX,R,b,background\n')
m=hdr.split(' m=')[1].split()[0]
for c in tg:
    s0=e*complex(sg*c.real,c.imag)+e*(0.004+0.01j)
    S=F.Shifted(*A,s0); q=S.pairs(nk=int(E('NK','40')),loose=True); del S; n=0; near=[]
    for s,W,res in q:
        if res>float(E('RES','1e-6')) or abs(s-s0)>.45*e: continue
        gv=F.gauge_violation(P,P.to_physical(W),s,rmax=60); z=complex(sg*s.real,s.imag)/e; n+=1; near.append((abs(z-c),z,gv,res))
        f.write('%s,%s,%d,%.8f,%d,%d,%.5f,%.5f,%.7f,%.7f,%.1e,%.1e,%d,%d,%s,%.1f,%s,%s\n'%(mat,m,l,w,k,par,c.real,c.imag,z.real,z.imag,res,gv,G.Ns,G.Nth,os.environ['LMAX'],R,E('BSTR','4.5'),'/'.join(bg.split('/')[-3:])))
    f.flush(); near.sort(key=lambda x:x[0])
    print(tag,mat,'m',m,'w %.4f k%d p%d'%(w,k,par),'target %.4f%+.4fi'%(c.real,c.imag),n,'found; nearest:',' '.join('%.4f%+.4fi(gv %.0e)'%(z.real,z.imag,g) for _,z,g,_ in near[:4]),'%.0fs'%(time.time()-t0),flush=True)

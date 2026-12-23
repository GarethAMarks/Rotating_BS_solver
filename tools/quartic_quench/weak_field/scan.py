"""scan.py m Nr Nl lam_list(or a:b:n geometric) tag -> scan_<m>_<tag>.csv: all growing modes per (g, k, parity). lam = g/4pi"""
import sys; sys.path.insert(0,'.')
from gpp import *
import os; CUT=float(os.environ.get('CUT','2e-5'))
m,Nr,Nl=map(int,sys.argv[1:4]); a,b,n=sys.argv[4].split(':'); L=np.geomspace(float(a),float(b),int(n)); tag=sys.argv[5]
fo=open('scan_%d_%s.csv'%(m,tag),'w'); fo.write('m,g,E,k,parity,re,im,n_growing,neg\n'); c=E=None; Rold=None
for lam in L:
    g=4*np.pi*lam; Rtf=np.pi*np.sqrt(lam); R=max({1:70,2:110,3:150,4:200,5:240,6:290}[m], 1.7*Rtf+30*m)
    s=Star(m,Nr=Nr,Nl=Nl,R=R)
    if c is None: s.background(0.); gs=np.r_[1,2,3,np.geomspace(3,lam,int(np.log(lam/3)/.3)+2)[1:]]*4*np.pi if lam>3 else np.linspace(0,g,4)[1:]; c,E=s.c,s.E
    else:                                                  # interpolate the previous star to the new radial grid
        o=prev; F=c.reshape(Nl,-1)/np.sqrt(o.w[:-1]); x=np.r_[0,o.r]
        from scipy.interpolate import BarycentricInterpolator as BI
        rn=np.minimum(s.r[:-1],o.R); c=np.array([BI(x,np.r_[0,q,0])(rn)*(s.r[:-1]<=o.R) for q in F]); c=(c*np.sqrt(s.w[:-1])).ravel(); c/=np.linalg.norm(c); gs=[g]
    for gg in gs: c,E=s.background(gg,c,E,tol=1e-11)
    prev=s
    assert (s.f[-1]>-1e-6).all()
    for k in range(0,2*m+4) if len(sys.argv)<7 else range(0,int(sys.argv[6])+1):
        for par in (0,1):
            w,neg=s.bdg(k,par); w=w[w.imag>CUT]; w=w[np.argsort(-w.imag)]
            q=w[0] if len(w) else 0j
            fo.write('%d,%.6g,%.8f,%d,%d,%.7f,%.7f,%d,%d\n'%(m,g,E,k,par,q.real,q.imag,len(w),neg))
    fo.flush()

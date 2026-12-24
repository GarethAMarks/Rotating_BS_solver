"""k = 2 strong branch near threshold and all k on a finer omega grid, flat space"""
from qb import *; import pickle
from multiprocessing import Pool
R0,N0,nl0,B0=pickle.load(open('bg0.pkl','rb')); R2,N2,nl2,B2=pickle.load(open('bg2.pkl','rb')); R1,N1,nl1,B1=pickle.load(open('bg1.pkl','rb'))
def job(a):
    src,w,k=a; R,N,nl,B={0:(R0,N0,nl0,B0),1:(R1,N1,nl1,B1),2:(R2,N2,nl2,B2)}[src]; G=Grid(R,N); L=[]
    for s in ((.1+.03j)*w,.25+.1j) if src==0 else ((.11+.03j)*w,):
        chi,X,res=modes(operator(2,k,w,G,B[w],nl,1,min(nl+2,40)),s,60); L+=[z for z,q in zip(chi,res) if q<1e-6 and z.imag>1e-4 and abs(z)>.012 and abs(z.real)>1e-3]
    return src,w,k,(max(L,key=lambda z:z.imag) if L else 0)
if __name__=='__main__':
    J=[(0,w,k) for w in sorted(B0) if w>.47 for k in range(1,7)]+[(1,w,k) for w in sorted(B1)[::3] if .3<w<.47 for k in (2,3)]+[(2,w,2) for w in sorted(B2)[::2] if w>.228]
    with open('flat_rates.csv','w') as f:
        f.write('omega,k,chi_re,chi_im\n')
        for s,w,k,z in Pool(1).imap(job,J): f.write('%.5f,%d,%.6f,%.6f\n'%(w,k,complex(z).real,complex(z).imag)); f.flush()

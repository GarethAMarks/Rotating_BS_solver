"""signed energies of the slow modes (|Re chi|<.05), k=1,2,3 both parities, bg3 (nl 56)"""
from qb import *; import pickle,sys
R,N,nl,B=pickle.load(open('bg3.pkl','rb')); G=Grid(R,N); M=52
print(R,N,nl,['%.4f'%w for w in sorted(B)])
def job(a):
    w,k,p=a; A=operator(2,k,w,G,B[w],nl,p,M); out={}
    chi,X,res=modes(A,(.01+.03j)*w,60)
    for z,x,r in zip(chi,X.T,res):
        if r<1e-6 and abs(z)<.06:
            x=x.reshape(N,-1); u,v=x[:,:M],x[:,M:]; n=((w+z.real)*(abs(u)**2).sum()-(w-z.real)*(abs(v)**2).sum())/(abs(x)**2).sum(); out[z]=n*z.real
    print('w %.4f k%d %+d'%(w,k,p),' '.join('%.5f%s%s'%(z.real,'(%+.1ei)'%z.imag if abs(z.imag)>1e-7 else '','-' if e<0 else '+') for z,e in sorted(out.items(),key=lambda t:t[0].real)),flush=True)
for x in map(float,sys.argv[1].split(',')):
    for k in (1,2,3):
        for p in (1,-1): job((min(B,key=lambda q:abs(q-x)),k,p))

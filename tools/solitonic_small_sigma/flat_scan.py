from qb import *; import pickle,sys
R,N,nl,B=pickle.load(open('bg3.pkl','rb')); G=Grid(R,N)
for x in map(float,sys.argv[1].split(',')):
    w=min(B,key=lambda q:abs(q-x))
    for k in map(int,sys.argv[2].split(",")):
        for p in (1,-1):
            L=[]
            for s in (.03,.25,-.25):
                chi,X,res=modes(operator(2,k,w,G,B[w],nl,p,52),(s+.03j)*w,60); L+=[z for z,q in zip(chi,res) if q<1e-6 and all(abs(z-y)>1e-6 for y in L)]
            g=max(L,key=lambda z:z.imag); print('w %.4f k%d %+d'%(w,k,p),len(L),'max Im %.1e at %.5f'%(g.imag,g.real),'| slow:',' '.join('%.5f'%z.real for z in sorted(L,key=lambda z:z.real) if abs(z.real)<.03),flush=True)

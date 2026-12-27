"""predict crossings of opposite-energy modes from three m=5 stars by matching modes across lambda (linear fits)"""
import pandas as pd,numpy as np
from scipy.optimize import linear_sum_assignment as lsa
W=pd.read_csv('/mnt/project-files/quasi_radial_modes/data/quartic_quench/convergence/wide_modes.csv'); W=W[W.star.str.startswith('q5')]
W['L']=W.star.str.extract(r'_L(\d+)')[0].astype(int); LS=[10000,10100,10200]
def match(a,b,s0):   # match modes by frequency after shift guess
    C=abs(a[:,None]+s0-b[None]); i,j=lsa(np.minimum(C,2e-3)); return i,j
out=[]
for (k,p),d in W.groupby(['k','parity']):
    tr={}
    for sg in(-1,1):
        X=[]
        for L in LS:
            x=d[d.L==L]; r=x[(np.sign(x.E_sign)==sg)&(abs(x.chi_im)<1e-3)&(x.chi_im>-1e-3)]; X.append(np.sort(r.chi_re.values))
        i,j=match(X[1],X[0],0); j2=dict(zip(*match(X[1],X[2],0))); T=[]
        for a,b in zip(i,j):
            if a in j2:
                v=[X[0][b],X[1][a],X[2][j2[a]]]
                if abs(v[0]-2*v[1]+v[2])<1.5e-4 and abs(v[2]-v[0])<2e-3: T.append(np.polyfit([-100,0,100],v,1))
        tr[sg]=T
    for n in tr[-1]:
        if n[1]>-1e-3: continue
        for q in tr[1]:
            ds=n[0]-q[0]
            if abs(ds)>2e-7:
                x=-(n[1]-q[1])/ds
                if -1100<x<1500: out.append((k,p,10100+x,n[1]+n[0]*x,ds))
O=pd.DataFrame(out,columns='k par lam re dslope'.split()).sort_values('lam'); O.to_csv("f5/cross0.csv",index=False)

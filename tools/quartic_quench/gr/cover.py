# union of the discs fully converged around each shift, per sector; a gap means modes could be missed
import pandas as pd,numpy as np,glob,sys
SH=dict(T=-.0525+.002j,Q=-.032+.002j,W=-.018+.002j,V=-.042+.002j,U=-.060+.002j); C={}
for f in glob.glob('cp/q*_[WVUTQ].csv'):
    d=pd.read_csv(f,dtype=str,on_bad_lines='skip'); g=f[-5]; st=f.split('/')[1][:-6]
    for c in ['k','chi_re','chi_im','residual']: d[c]=pd.to_numeric(d[c],errors='coerce')
    d=d.dropna(subset=['k','chi_re'])
    for (k,p),x in d.groupby(['k','parity']):
        r=abs(x.chi_re+1j*x.chi_im-SH[g]); bad=r[x.residual>1e-6]; R=bad.min() if len(bad) else r.max(); C.setdefault((st,int(k),p),[]).append((SH[g].real-R,SH[g].real+R,g))
n=0
for key in sorted(C):
    iv=sorted(C[key]); e=iv[0][1]; 
    for a,b,g in iv[1:]:
        if a>e+1e-4: print(key,'gap %.4f .. %.4f'%(e,a)); n+=1
        e=max(e,b)
    if e<0.0 or iv[0][0]>-.0625: print(key,'range %.4f .. %.4f'%(iv[0][0],e))
print(n,'gaps of',len(C),'sectors')

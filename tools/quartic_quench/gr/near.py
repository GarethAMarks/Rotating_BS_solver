"""near.py [TOL] : large-box sweeps (cp/*_{W,V,U}.csv). Merges the three shifts per sector, lists conjugate pairs and the closest approaches (< TOL) of real modes of opposite canonical energy -> near.csv, and compares with grid 3 (R=110)."""
import pandas as pd,numpy as np,glob,sys,re
TOL=float(sys.argv[1]) if len(sys.argv)>1 else 2.5e-4
def rd(f):
    d=pd.read_csv(f,dtype=str,on_bad_lines='skip')
    for c in d.columns[4:].tolist()+['k']: d[c]=pd.to_numeric(d[c],errors='coerce')
    d=d.dropna(subset=['k','chi_re','chi_im','residual','E_sign']); d['k']=d.k.astype(int); d['f']=f.split('_')[-1][0]; return d
D=pd.concat([rd(f) for f in glob.glob('cp/q*_[WVUTQ].csv')]); D=D[(D.residual<1e-7)&(abs(D.chi_im)<2e-3)]
F=pd.concat([rd(f) for f in glob.glob('cp/q*_[3M].csv')]); F=F[F.residual<1e-5]
out=[];wide=[]
for (st,k,p),d in D.groupby(['star','k','parity']):
    d=d.sort_values(['chi_re','residual']); keep=[]
    for i,x in d.iterrows():
        z=x.chi_re+1j*x.chi_im
        if not any(abs(z-(y.chi_re+1j*y.chi_im))<1e-6 for y in keep[-8:]): keep.append(x)
    d=pd.DataFrame(keep); wide.append(d); n=d[(d.E_sign<0)&(abs(d.chi_im)<1e-6)]; q=d[(d.E_sign>0)&(abs(d.chi_im)<1e-3)]
    for _,x in d[(d.chi_im>2e-7)&(abs(d.chi_re)>3e-5)].iterrows():
        if (abs(d.chi_re-1j*d.chi_im*-1-(x.chi_re-1j*x.chi_im))<.3*x.chi_im).any(): out.append((st,k,p,'pair',x.chi_re,x.chi_im,0))
    for _,x in n.iterrows():
        if len(q):
            j=(abs(q.chi_re-x.chi_re)).values.argmin(); g=q.chi_re.values[j]-x.chi_re
            if abs(g)<TOL and abs(x.chi_re)>1e-4: out.append((st,k,p,'near',x.chi_re,q.chi_im.values[j],g))
W=pd.concat(wide); W.to_csv('wide_modes.csv',index=False)
O=pd.DataFrame(out,columns='star k parity kind re im gap'.split()); O.to_csv('near.csv',index=False); print(O.to_string())
for st,d in W.groupby('star'):
    f=F[F.star==st]; e=[];en=[]
    for (k,p),x in d.groupby(['k','parity']):
        y=f[(f.k==k)&(f.parity==p)]
        if not len(y): continue
        c=abs((x.chi_re+1j*x.chi_im).values[:,None]-(y.chi_re+1j*y.chi_im).values[None]).min(1); r=(x.chi_re.between(y.chi_re.min(),y.chi_re.max())).values; e+=list(c[r]); en+=list(c[r&(x.E_sign<0).values])
    print(st,'modes',len(d),'neg',(d.E_sign<0).sum(),'sectors',d.groupby(['k','parity']).ngroups,'Re min %.4f'%d.chi_re.min(),'vs fine R110: median %.1e 95%% %.1e max %.1e | neg median %.1e max %.1e'%(np.median(e),np.quantile(e,.95),max(e),np.median(en),max(en)) if e else '')

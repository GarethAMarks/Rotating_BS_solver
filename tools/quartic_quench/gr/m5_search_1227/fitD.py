"""fitD.py : squared separation D=(chi1-chi2)^2 of the closest opposite-energy (or conjugate) pairs in f5/ and wide R=220 sweeps, fitted by s^2 (lam-lam0)^2 - 4c^2"""
import pandas as pd,numpy as np,glob,re,sys
R=[]
for f in glob.glob('f5/q5_*.csv')+glob.glob('cp/q5_*_[WVUTQ].csv'):
    try: d=pd.read_csv(f,dtype=str,on_bad_lines='skip')
    except Exception: continue
    for c in ['k','chi_re','chi_im','residual','E_sign']: d[c]=pd.to_numeric(d[c],errors='coerce')
    d['L']=int(re.search(r'_L(\d+)_',f)[1]); R.append(d)
W=pd.concat(R); W=W[(W.residual<1e-7)&(abs(W.chi_im)<1e-3)&(W.chi_re<-1e-3)].copy(); P=[]
for (L,k,p),d in W.groupby(['L','k','parity']):
    z=(d.chi_re+1j*d.chi_im).values; e=d.E_sign.values
    for i in np.where(z.imag>2e-7)[0]:
        if (abs(z.conj()-z[i])<.2*z[i].imag).any(): P.append((L,k,p,z[i].real,-4*z[i].imag**2,'res'))
    r=abs(z.imag)<3e-7; n=np.unique(np.round(z[r&(e<0)].real,8)); q=np.unique(np.round(z[r&(e>0)].real,8))
    for a in n:
        for b in q:
            if abs(a-b)<4e-4: P.append((L,k,p,(a+b)/2,(a-b)**2*1.0,'+' if a>b else '-'))
P=pd.DataFrame(P,columns='L k p re D side'.split())
P=P.loc[[i for i in P.index]].drop_duplicates(['L','k','p','D']); P.to_csv('f5/pairsD.csv',index=False)
C=pd.read_csv('f5/cross0.csv')
def near(c,tol=2.2e-4,dl=130):
    s=c.dslope; x=P[(P.k==c.k)&(P.p==c.par)&(abs(P.L-c.lam)<dl)]; out=[]
    for _,r in x.iterrows():
        rp=c.re+(r.L-c.lam)*c.smean
        if abs(r.re-rp)<6e-5: out.append(r)
    return pd.DataFrame(out)
if __name__=='__main__':
    print(P.sort_values(['k','p','re','L']).to_string())

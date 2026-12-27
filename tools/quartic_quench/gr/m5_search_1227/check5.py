"""check5.py STAR PREFIX : merge a star's sweeps f5/<STAR>_<PREFIX>?_*.csv; list pairs with |Im|>2e-8 of either sign and the closest opposite-energy approaches, count modes, coverage per sector"""
import pandas as pd,numpy as np,glob,sys
st,pre=sys.argv[1:3]; R=[]
for f in glob.glob(f'f5/{st}_{pre}?_*.csv'): d=pd.read_csv(f); d['s']=f.split('_')[-2][1]; R.append(d)
D=pd.concat(R); print('files',len(R)); B=D[(D.residual<1e-7)]; tot=neg=0; near=[]; cov=[]; allm=[]
for (k,p),d in B.groupby(['k','parity']):
    # contiguous coverage: each shift's converged range
    rg=sorted((x.chi_re.min(),x.chi_re.max()) for _,x in d.groupby('s')); g=[rg[i+1][0]-rg[i][1] for i in range(len(rg)-1)]
    cov.append((k,p,len(rg),'%.4f'%rg[0][0],'%.4f'%rg[-1][1],'gap' if any(x>0 for x in g) else 'ok'))
    d=d.sort_values('residual'); keep=[]
    for _,x in d.iterrows():
        if not any(abs(x.chi_re-y.chi_re)+abs(x.chi_im-y.chi_im)<1e-6 for y in keep): keep.append(x)
    d=pd.DataFrame(keep).sort_values('chi_re'); allm.append(d); d=d[abs(d.chi_im)<1e-3]; tot+=len(d); neg+=(d.E_sign<0).sum()
    z=(d.chi_re+1j*d.chi_im).values
    for x,c in zip(d.itertuples(),z):
        if x.chi_im>2e-8 and abs(c.real)>3e-5: 
            conj=(abs(z-c.conjugate())<.3*c.imag).any()
            if conj or x.chi_im>1e-5 or abs(x.im_from_flux/x.chi_im-1)>.2: print('  PAIR' if conj else '  im?',k,p,'%.6f %.2e'%(x.chi_re,x.chi_im),'E',x.E_sign,'flux %.1e'%x.im_from_flux,'gv %.0e'%x.gauge_viol)
    r=d[abs(d.chi_re)>1e-4]; n=r[r.E_sign<0]; q=r[r.E_sign>0]
    for x in n.itertuples():
        j=abs(q.chi_re-x.chi_re).values.argmin(); near.append((abs(q.chi_re.values[j]-x.chi_re),k,p,x.chi_re))
print('modes',tot,'neg',neg); print('closest',[('%.1e'%a,k,p,'%.5f'%r) for a,k,p,r in sorted(near)[:8]])
print('sector cover',[c for c in cov if c[2]<3 or c[5]!='ok']); print('most negative-Re negative-energy',min((r,k,p) for a,k,p,r in near))
pd.concat(allm).to_csv(f'f5/ALL_{st}_{pre}.csv',index=False)

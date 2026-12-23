"""inside.py : medium-grid modes inside the discs fully converged on the fine (and coarse) grid but without a partner there -> modes_unmatched.csv"""
import pandas as pd,numpy as np,glob
M=pd.read_csv('modes_convergence.csv'); tot=dict()
def discs(st,k,p,t):
    out=[]
    for f,sh0 in ((('cp/%s_%s.csv'%(st,t)),None),):
        pass
    for g,sh in {'3':(('3',-.015),('M',-.052)),'1':(('1',-.015),)}[t]:
        s=.008 if k==0 and g!='M' else sh
        try: d=pd.read_csv('cp/%s_%s.csv'%(st,g),dtype=str,on_bad_lines='skip')
        except FileNotFoundError: continue
        d=d[(d.k==str(k))&(d.parity==p)]
        if not len(d): continue
        z=pd.to_numeric(d.chi_re)+1j*pd.to_numeric(d.chi_im); r=abs(z-(s+.002j)); bad=r[pd.to_numeric(d.residual)>1e-6]; out.append((s+.002j,bad.min() if len(bad) else r.max()))
    return out
U=[]
for t in '31':
    for (st,k,p),d in M.groupby(['star','k','parity']):
        D=discs(st,k,p,t)
        if not D: continue
        for _,x in d.iterrows():
            z=x.re_2+1j*x.im_2; ins=any(abs(z-s)<R-2e-4 for s,R in D); a=tot.setdefault((t,st),[0,0,0,0]); a[0]+=1; a[1]+=ins; m=np.isfinite(x['d_'+t]) if 'd_'+t in x else False; a[2]+=m; a[3]+=(ins and not m)
            if ins and not m: U.append((t,st,k,p,x.re_2,x.im_2,x.E_sign,x.residual))
print('grid star: modes, inside disc, matched, inside but unmatched'); [print(k,v) for k,v in tot.items()]
U=pd.DataFrame(U,columns='grid star k parity re im E res'.split()); U.to_csv('modes_unmatched.csv',index=False); print(U.to_string())
n=M[(M.E_sign<0)&(M.trivial==0)]
for st,d in n.groupby('star'): print(st,'neg: matched',d.d_3.notna().sum(),'of',len(d),'max d3 %.1e'%d.d_3.max(),'median %.1e'%d.d_3.median(),'gv max neg %.1e'%d.gauge_viol.max(),'all %.1e'%M[(M.star==st)&(M.trivial==0)&(M.gauge_viol>0)].gauge_viol.max(), 'd3>1e-5:',[(x.k,x.parity,round(x.chi_re,4),'%.0e'%x.d_3) for _,x in d[d.d_3>1e-5].iterrows()])
print(M[M.trivial==0].groupby('star').size())

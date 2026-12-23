"""match.py : one-to-one matching of the modes of each star between grids, sector by sector -> modes_convergence.csv, sectors_convergence.csv, summary.
Grids 1 coarse, 2 medium (reference), 3 fine (projected angular basis, cp/); G finer background; R/S outer boundary at 250/400; O old square collocation (conv/, grid B).
chi = value on grid 3 if the mode is there, else on grid 2."""
import pandas as pd,numpy as np,glob
from scipy.optimize import linear_sum_assignment as lsa
def rd(f):
    d=pd.read_csv(f,dtype=str,on_bad_lines='skip')
    for c in d.columns[4:].tolist()+['k']: d[c]=pd.to_numeric(d[c],errors='coerce')
    d=d.dropna(subset=['k','chi_re','chi_im','residual','E_sign']); d['k']=d.k.astype(int); return d   # a header written twice by two jobs is dropped
LAB={'1':'coarse','3':'fine','O':'old collocation','G':'finer background','R':'R=250','S':'R=400'}; TOL=5e-4
old=pd.concat([rd(f) for f in glob.glob('conv/q*_B.csv')]); old['grid']='O'
D=pd.concat([rd(f) for f in glob.glob('cp/q*_[123GRS].csv')]+[old])
def low(tag,to):
    # modes of the lower sweep that the first sweep on the same grid does not have
    out=[]
    for f in glob.glob('cp/q*_%s.csv'%tag):
        d=rd(f); d['grid']=to; d=d[d.residual<1e-5]
        for (st,k,p),x in d.groupby(['star','k','parity']):
            y=D[(D.star==st)&(D.k==k)&(D.parity==p)&(D.grid==to)&(D.residual<1e-3)]; c=abs((x.chi_re+1j*x.chi_im).values[:,None]-(y.chi_re+1j*y.chi_im).values[None]) if len(y) else np.ones((len(x),1)); out.append(x[c.min(1)>2e-6])
    return out
D=pd.concat([D]+low('L','2')+low('M','3')).drop_duplicates(['star','k','parity','grid','chi_re','chi_im']); D['chi']=D.chi_re+1j*D.chi_im
rows=[]; sec=[]
for (st,k,p),d in D.groupby(['star','k','parity']):
    g={t:x.reset_index(drop=True) for t,x in d.groupby('grid')}
    if '2' not in g: continue
    # reference modes: converged Krylov pairs with small Im
    b=g['2']; b=b[(b.residual<1e-5)&(abs(b.chi_im)<3e-3)].reset_index(drop=True); R=[dict(star=st,m=int(st[1]),k=k,parity=p,chi_re=x.chi_re,chi_im=x.chi_im,finest='2',residual=x.residual,matter=x.matter,gauge_viol=x.gauge_viol,E_sign=x.E_sign,im_from_flux=x.im_from_flux,re_2=x.chi_re,im_2=x.chi_im) for _,x in b.iterrows()]
    s=dict(star=st,m=int(st[1]),k=k,parity=p,n_modes=len(b),re_min=b.chi_re.min(),re_max=b.chi_re.max())
    for t in '13OGRS':
        if t not in g: continue
        y=g[t][g[t].residual<1e-3].reset_index(drop=True); c=abs(b.chi.values[:,None]-y.chi.values[None]); i,j=lsa(np.minimum(c,TOL*2)); ok=0
        for a,e in zip(i,j):
            if c[a,e]>TOL: continue
            z=y.iloc[e]; ok+=1; r=R[a]; r['re_'+t],r['im_'+t],r['d_'+t]=z.chi_re,z.chi_im,c[a,e]
            if t=='3': r['chi_re'],r['chi_im'],r['finest'],r['residual']=z.chi_re,z.chi_im,'3',z.residual
            if t=='3' and z.E_sign!=0 and z.gauge_viol<r['gauge_viol']: r['gauge_viol'],r['E_sign'],r['matter']=z.gauge_viol,z.E_sign,z.matter
            if t in 'RS' and z.E_sign!=0: r['flux_'+t]=z.im_from_flux
        # converged modes of the other grid, inside the reference range, without a partner on B
        yy=y[(y.residual<1e-7)&(abs(y.chi_im)<3e-3)&y.chi_re.between(b.chi_re.min(),b.chi_re.max())]; extra=[u for u in yy.index if not any(e==u and c[a,e]<=TOL for a,e in zip(i,j))]
        dd=[c[a,e] for a,e in zip(i,j) if c[a,e]<=TOL]; s['matched_'+t]=ok; s['extra_'+t]=len(extra); s['med_'+t]=np.median(dd) if dd else np.nan; s['max_'+t]=max(dd) if dd else np.nan
        if extra: s['extra_list_'+t]=' '.join('%.5f%+.1ei'%(yy.chi_re[u],yy.chi_im[u]) for u in extra)
    rows+=R; sec.append(s)
M=pd.DataFrame(rows); a=abs(M.chi_re+1j*M.chi_im)
# not oscillation modes: change of phase or amplitude (k=0 even), vertical and horizontal displacement (k=0 odd, k=1 even)
M.insert(4,'trivial',(((M.k==0)&(M.parity=='e')&(a<1e-4))|((M.k==0)&(M.parity=='o')&(a<2.5e-3)&(abs(M.chi_re)<1e-5))|((M.k==1)&(M.parity=='e')&(a<2.5e-3)&(abs(M.chi_re)<2e-5))).astype(int))
M=M.sort_values(['m','k','parity','chi_re']); S=pd.DataFrame(sec)
M.to_csv('modes_convergence.csv',index=False,float_format='%.10g'); S.to_csv('sectors_convergence.csv',index=False,float_format='%.4g')
if __name__=='__main__':
    for st,d in M.groupby('star'):
        z=S[S.star==st]; print(st,'modes',len(d),'k 0..%d'%d.k.max(),'negative energy',((d.E_sign<0)&(d.trivial==0)).sum(),'trivial',d.trivial.sum())
        for t in '13OGRS':
            if 'd_'+t in d and d['d_'+t].notna().any():
                q=z[z['matched_'+t].notna()]; e=d['d_'+t].dropna(); print('   %-16s sectors %2d matched %d of %d, extra %d; |d| median %.1e, 95%% %.1e, max %.1e'%(LAB[t],len(q),q['matched_'+t].sum(),q.n_modes.sum(),q['extra_'+t].sum(),e.median(),e.quantile(.95),e.max()))
        e=d[d.trivial==0]; print('   largest Im:',[(int(x.k),x.parity,round(x.chi_re,5),'%.1e'%x.chi_im,x.E_sign,'%.1e'%x.im_from_flux) for _,x in e.nlargest(4,'chi_im').iterrows()])
    for _,x in S.iterrows():
        for t in '13OGRS':
            if isinstance(x.get('extra_list_'+t),str): print(x.star[:2],x.k,x.parity,t,x['extra_list_'+t][:200])

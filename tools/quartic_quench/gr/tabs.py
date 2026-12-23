"""tabs.py : summary of the six (+2) stars -> stars_summary.csv and LaTeX rows"""
import pandas as pd,numpy as np
M=pd.read_csv('modes_convergence.csv'); S=pd.read_csv('sectors_convergence.csv'); M=M[M.trivial==0]
MASS={'q1_L1000_w0.90':1.946,'q2_L1000_w0.92':2.094,'q3_L3000_w0.90':3.725,'q4_L4000_w0.90':4.505,'q5_L10000_w0.90':6.457,'q6_L10000_w0.90':6.888,'q5_L10200_w0.90':6.498,'q6_L9800_w0.90':6.847}
def ex(x):
    if not np.isfinite(x) or x==0: return '--'
    a,b=('%.1e'%x).split('e'); return r'$%s\times10^{%d}$'%(a,int(b))
out=[]
for st,d in M.groupby('star'):
    s=S[S.star==st]; m=int(st[1]); lam=int(st.split('_L')[1].split('_')[0]); w=float(st.split('_w')[1]); r=dict(star=st,m=m,lam=lam,omega=w,M=MASS[st],lamM2=lam*MASS[st]**2,kmax=d.k.max(),modes=len(d),negative=(d.E_sign<0).sum(),sectors=len(s))
    for t in '13G':
        if 'matched_'+t in s:
            q=s[s['matched_'+t].notna()]; r['n_'+t]=q.n_modes.sum(); r['matched_'+t]=q['matched_'+t].sum(); r['extra_'+t]=q['extra_'+t].sum(); e=d['d_'+t].dropna(); r['med_'+t]=e.median(); r['p95_'+t]=e.quantile(.95); r['max_'+t]=e.max()
    # resonances: growing with a damped partner of equal Re
    P=[]
    for _,x in d[(d.chi_im>2e-7)].iterrows():
        y=d[(d.k==x.k)&(d.parity==x.parity)&(abs(d.chi_re-x.chi_re)<3e-6)&(abs(d.chi_im+x.chi_im)<.25*x.chi_im)]
        if len(y) and x.k>0: P.append((x.k,x.parity,x.chi_re,x.chi_im,x.get('im_2'),x.get('im_1'),x.get('im_G')))
    r['resonances']=' ; '.join('k%d%s %.6f Im %.3e (grids 2,1,G: %s)'%(p[0],p[1],p[2],p[3],', '.join('%.3e'%v for v in p[4:] if v==v and v is not None)) for p in P)
    if 'im_S' in d:
        z=d[(d.E_sign<0)&d.im_S.notna()]; 
        if len(z): x=z.loc[z.im_S.idxmax()]; r.update(gw_k=x.k,gw_re=x.chi_re,gw_R110=x.im_2,gw_R250=x.im_R,gw_R400=x.im_S,gw_flux=x.flux_S)
    out.append(r)
T=pd.DataFrame(out).sort_values(['m','lam']); T.to_csv('stars_summary.csv',index=False,float_format='%.5g'); print(T.T.to_string())

"""pairtab.py : large-box resonances on both grids -> resonances.csv, and LaTeX pieces in /tmp/nt"""
import pandas as pd,numpy as np,glob,json
O=pd.read_csv('near.csv'); W=pd.read_csv('wide_modes.csv'); rows=[]; dif=[]
for f in glob.glob('diag/q*_w2_*.csv'):
    st='_'.join(f.split('/')[1].split('_')[:3]); d=pd.read_csv(f); d=d[(d.residual<1e-8)&(abs(d.chi_im)<1e-3)]
    if not len(d): continue
    k,p=int(d.k.iloc[0]),d.parity.iloc[0]; w=W[(W.star==st)&(W.k==k)&(W.parity==p)&(W.residual<1e-8)]; a=(w.chi_re+1j*w.chi_im).values
    for _,x in d.iterrows():
        c=abs(a-(x.chi_re+1j*x.chi_im)); dif.append((st,k,p,x.chi_re,x.chi_im,x.E_sign,c.min()))
D=pd.DataFrame(dif,columns='star k parity re im E d'.split())
for _,x in O[O.kind=='pair'].iterrows():
    y=D[(D.star==x.star)&(D.k==x.k)&(D.parity==x.parity)&(abs(D.re-x.re)<3e-5)&(D.im>1e-6)]; rows.append(dict(star=x.star,k=x.k,parity=x.parity,re=x.re,im_R220=x.im,re_R260=y.re.iloc[0] if len(y) else np.nan,im_R260=y.im.iloc[0] if len(y) else np.nan))
R=pd.DataFrame(rows).sort_values(['star','k','re']); R.to_csv('resonances.csv',index=False); print(R.to_string())
n=D[D.E<0]; print('second grid vs first: all n=%d median %.1e 95%% %.1e max %.1e; negative n=%d max %.1e'%(len(D),D.d.median(),D.d.quantile(.95),D.d.max(),len(n),n.d.max()))
ex=lambda x: r'%s\times10^{%d}'%(('%.1e'%x).split('e')[0],int(('%.1e'%x).split('e')[1]))
par=dict(e='even',o='odd'); t=''; res={}
for _,x in R.iterrows():
    L=x.star.split('_L')[1].split('_')[0]; t+='$m=%s$, $\\lambda=%s$ & $k=%d$, %s & $%.5f$ & $%s$ & %s\\\\\n'%(x.star[1],L,x.k,par[x.parity],x.re,ex(x.im_R220),'$%s$'%ex(x.im_R260) if x.im_R260==x.im_R260 else '--')
for st,d in R.groupby('star'): x=d.loc[d.im_R220.idxmax()]; res[st]='$%s$ ($k=%d$)'%(ex(x.im_R260 if x.im_R260==x.im_R260 else x.im_R220),x.k)
open('./pairs.tex','w').write(t); json.dump(res,open('./res.json','w')); print(t,res)

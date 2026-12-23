"""quartic_quench.pdf: (a) weak-field maximal growth rate against lambda M^2; (b) m=2, omega=0.92 stars in full GR against the weak-field prediction."""
import sys,re,numpy as np,pandas as pd,matplotlib; matplotlib.use('Agg')
from matplotlib import rc
import matplotlib.pyplot as plt
rc('text',usetex=True); rc('font',size=14); rc('legend',fontsize=12); rc('text.latex',preamble=r'\usepackage{cmbright}')
plt.rcParams.update({'font.size':14,'legend.fontsize':12,'axes.labelsize':14,'xtick.labelsize':14,'ytick.labelsize':14,'font.family':'sans-serif','font.serif':['Tahoma']})
W,GR,OUT=sys.argv[1:4]
d=pd.read_csv(W); fig,(a,b)=plt.subplots(1,2,figsize=(12.5,4.9)); C=['#4477AA','#EE6677','#228833','#AA7700','#66CCEE','#AA3377']
f=lambda q:(q.im/abs(q.E))
for m in range(1,7):
    e=d[d.m==m].copy(); e['y']=f(e); best=e.groupby(['lambda_M2','im_cut']).y.max().reset_index().sort_values(['lambda_M2','im_cut']).drop_duplicates('lambda_M2')
    y=best.y.where(best.y>0); a.plot(best.lambda_M2,y,'-o',color=C[m-1],ms=2.5,lw=1.6,label='$m=%d$'%m)
a.set(xscale='log',yscale='log',xlim=(20,8e5),ylim=(2e-4,1.),xlabel=r'$\lambda M^2$',ylabel=r'$\max\,\mathrm{Im}\,\chi/(\mu-\omega)$'); a.legend(ncol=2,loc='upper right'); a.set_title('(a) weak field',loc='left',fontsize=14)
g=pd.read_csv(GR); M=g.drop_duplicates('lam').set_index('lam').M
for k,c,mk in ((1,'#4477AA','s'),(2,'#EE6677','o')):
    q=g[(g.k==k)&(g.im>0)]; b.plot(q.lam,q.im,mk,color=c,ms=7,label='full GR, $k=%d$'%k)
    e=d[(d.m==2)&(d.k==k)&(d.parity==0)].sort_values(['lambda_M2','im_cut']).drop_duplicates('lambda_M2')
    L=np.geomspace(100,3000,400); MM=np.exp(np.interp(np.log(L),np.log(M.index),np.log(M.values))); y=np.interp(np.log(L*MM**2),np.log(e.lambda_M2),e.im)*MM**2; b.plot(L,np.where(y>1e-7,y,np.nan),'-',color=c,lw=1.5,label='weak field, $k=%d$'%k)
s=g[g.im==0].groupby('lam').k.nunique(); b.set(xscale='log',xlim=(90,3500),ylim=(-3e-4,1.05e-2),xlabel=r'$\lambda$',ylabel=r'$\mathrm{Im}\,\chi/\mu$')
q=g[(g.im==0)]; 
for k,c,mk in ((1,'#4477AA','s'),(2,'#EE6677','o')): t=q[q.k==k]; b.plot(t.lam*(.97 if k==1 else 1.03),0*t.lam,mk,mfc='w',color=c,ms=7)
b.legend(loc='upper right'); b.set_title(r'(b) $m=2$, $\omega=0.92\,\mu$',loc='left',fontsize=14)
for x in (a,b): x.grid(color='gainsboro',alpha=.7); x.set_axisbelow(True)
fig.tight_layout(); fig.savefig(OUT,bbox_inches='tight'); fig.savefig('/tmp/fig.png',dpi=80)

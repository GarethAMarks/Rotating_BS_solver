"""chi/(1-omega) of scalar, Dirac and Proca stars with the same l = m - s against 1-omega, with the Newtonian values at 1-omega = 0."""
import csv,sys
from pathlib import Path
from matplotlib import rc
import numpy as np
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
rc('text', usetex=True)
rc('font', size=14)
rc('legend', fontsize=12)
rc('text.latex', preamble=r'\usepackage{cmbright}')
fs = 14
fsl = 14
params = {'font.size': fs, 'legend.fontsize': fsl, 'axes.labelsize': fsl, 'xtick.labelsize': fs, 'ytick.labelsize': fs,
          'font.family': 'sans-serif', 'font.serif': ['Tahoma']}
plt.rcParams.update(params)
H=Path(sys.argv[1] if len(sys.argv)>1 else '.')
rd=lambda f:list(csv.DictReader(x for x in open(H/f) if x[0]!='#'))
P,L=rd('weak_field_points.csv'),rd('weak_field_limits.csv')
col=['k','#2f5fd0','#d62728','#2ca02c','#9467bd']; mk={'scalar':'o','dirac':'^','proca':'s'}
ls=(1,2,3,4); fig,ax=plt.subplots(2,4,figsize=(15,7.4),sharex=True,sharey='row')
for j,l in enumerate(ls):
    for k in range(l+2):
        q=[r for r in L if int(r['l'])==l and int(r['k'])==k]
        if not q: continue
        for i,part in enumerate(('re','im')):
            if i and k==0: continue
            f=lambda v:abs(v) if i==0 else v
            ax[i,j].plot([0],[f(float(q[0]['newton_'+part]))],marker='*',ms=17,color=col[k],mec='k',mew=.6,clip_on=False,zorder=6,ls='')
            for r in q:
                pts=sorted((1-float(p['omega']),f(float(p[part]))) for p in P if p['l']==str(l) and p['k']==str(k) and p['matter']==r['matter'])
                keep=[]
                for p in pts:
                    if p[0]<.0365 and (not keep or p[0]-keep[-1][0]>.0035): keep.append(p)
                ax[i,j].plot(*zip(*keep),ls='',marker=mk[r['matter']],ms=6,color=col[k],zorder=4)
                x=np.linspace(0,min(.036,float(r['cut'])),50); g=lambda n:float(r['X%d_%s'%(n,part)])
                n=[p for p in pts if p[0]<float(r['cut'])]; xx=np.array([p[0] for p in n]); yy=np.array([p[1] for p in n])
                ax[i,j].plot(x,np.polyval(np.polyfit(xx,yy,2),x),color=col[k],lw=.9,alpha=.6)
    ax[0,j].set_title(r'$\ell=%d$: scalar $m=%d$, Dirac $\frac{%d}{2}$, Proca $%d$'%(l,l,2*l+1,l+1),fontsize=14); ax[1,j].set_xlabel(r'$1-\omega/\mu$')
for a in ax.flat: a.grid(color='gainsboro',alpha=.7); a.set_xlim(0,.037)
ax[0,0].set_ylabel(r'$|\mathrm{Re}\,\chi|/(\mu-\omega)$'); ax[1,0].set_ylabel(r'$\mathrm{Im}\,\chi/(\mu-\omega)$'); ax[0,0].set_ylim(0,.5); ax[1,0].set_ylim(0,.16)
h=[plt.Line2D([],[],ls='',marker=mk[m],color='gray',ms=7) for m in mk]+[plt.Line2D([],[],ls='',marker='*',color='gray',mec='k',mew=.6,ms=15)]+[plt.Line2D([],[],color=c,lw=3) for c in col]
fig.legend(h,['scalar','Dirac','Proca','Newtonian limit']+[r'$k=%d$'%k for k in range(5)],ncol=9,loc='lower center',frameon=False,columnspacing=1.2,handletextpad=.4)
fig.tight_layout(rect=(0,.06,1,1)); fig.savefig(H/'weak_field_spectrum.pdf'); fig.savefig('/tmp/wf.png',dpi=70)

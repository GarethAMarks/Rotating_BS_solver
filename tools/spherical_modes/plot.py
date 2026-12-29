from matplotlib import rc
import numpy as np, csv, json
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
rc('text', usetex=True); rc('font', size=14); rc('legend', fontsize=12); rc('text.latex', preamble=r'\usepackage{cmbright}')
fs=14; fsl=14
plt.rcParams.update({'font.size':fs,'legend.fontsize':12,'axes.labelsize':fsl,'xtick.labelsize':fs,'ytick.labelsize':fs,'font.family':'sans-serif','font.serif':['Tahoma']})
T=[r for r in csv.DictReader(open('spherical_modes.csv'))]; st={r['star']:r for r in csv.DictReader(open('spherical_stars.csv'))}; W=json.load(open('along06.json'))
fig,ax=plt.subplots(1,2,figsize=(12.5,5)); a=ax[0]
C=[w['C'] for w in W]; col=plt.cm.viridis([0,.35,.6,.85])
for c,l,lab in zip(col,'023',['$l=0$','$l=2$','$l=3$']):
    y=[w['modes'][l][0][0]*w['M'] if w['modes'][l] else np.nan for w in W]; x=[u for u,v in zip(C,y) if np.isfinite(v)]; a.plot(x,[v for v in y if np.isfinite(v)],'o-',ms=4,color=c,label=lab)
clr=float(0.319); a.axvspan(clr,max(C),color='gainsboro',zorder=0); a.set_xlabel(r'$C_{\max}$'); a.set_ylabel(r'$\mathrm{Re}\,\chi\,M$'); a.set_ylim(0,None); a.legend(title=r'$\sigma_0=0.06$',loc='upper left')
a=ax[1]; L=[2,3,4,6,10,20]; col=plt.cm.viridis(np.linspace(0,.9,len(L))); M=float(st['a06']['M'])
for c,l in zip(col,L):
    q=[(float(r['Re_chi'])*M,-float(r['Im_chi'])*M) for r in T if r['star']=='a06' and r['l']==str(l) and r['parity']=='polar' and not r['note']]; q=np.array(sorted(q)); a.semilogy(q[:,0],q[:,1],'o-',ms=4,lw=1,color=c,label='$l=%d$'%l)
a.set_xlabel(r'$\mathrm{Re}\,\chi\,M$'); a.set_ylabel(r'$-\mathrm{Im}\,\chi\,M$'); a.legend(title=r'$\sigma_0=0.06,\ A_0=0.044$',ncol=2)
for a in ax: a.grid(color='gainsboro',alpha=.7); a.tick_params(direction='in',top=True,right=True)
fig.tight_layout(); fig.savefig('spherical_thin_shell_modes.pdf'); fig.savefig('prev.png',dpi=70)

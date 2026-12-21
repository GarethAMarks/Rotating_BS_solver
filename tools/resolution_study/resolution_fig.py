"""Resolution study figure: relative error of the mode frequency chi vs radial points Ns and angular functions Nth.
Input: resolution_ladder.json (same folder). Output: figures/resolution_rule.pdf"""
import json, numpy as np, matplotlib, sys
from pathlib import Path
matplotlib.use('Agg'); import matplotlib.pyplot as plt
here=Path(__file__).parent
plt.rcParams.update({'text.usetex':True,'text.latex.preamble':r'\usepackage{cmbright}\usepackage{xcolor}','font.family':'sans-serif',
  'font.size':14,'legend.fontsize':11,'axes.spines.top':False,'axes.spines.right':False,'savefig.bbox':'tight'})
D=json.load(open(here/'resolution_ladder.json'))
FLOOR=3e-6
# * = within 0.03 in omega of the family's M_max
lab={'d1w90k0':r'Dirac $\frac12$, .90','d1w80k0':r'Dirac $\frac12$, .80$^\ast$','d3w90k2':r'Dirac $\frac32$, .90, $k{=}2$',
 'd3w65k0':r'Dirac $\frac32$, .65','d9w65k0':r'Dirac $\frac92$, .65','d11w75k2':r'Dirac $\frac{11}{2}$, .75, $k{=}2$ ($N_\theta$-limited)',
 'p1w90k0':'Proca 1, .90','p1hw70k0':'Proca 1, .70','m1w80k0':r'mini 1, .80$^\ast$','m1w90k0':'mini 1, .90',
 'm1w90k2':r'mini 1, .90, $k{=}2$','m3w66k0u':'mini 3, .66 (growing)'}
fig,(a,b)=plt.subplots(1,2,figsize=(11,4.6))
mk='osD^v<>pXh*P'
for i,(t,d) in enumerate((t,D[t]) for t in lab if t in D):
    compact=d['LR']>0 or d['C']>0.1
    col='#c0392b' if compact else '#2c6fbb'
    ns=np.array([int(k) for k in d['errNs']]); e=np.maximum(np.array(list(d['errNs'].values())),FLOOR)
    o=np.argsort(ns); ns,e=ns[o],e[o]; keep=ns<200
    a.loglog(ns[keep],e[keep],marker=mk[i],color=col,lw=1.2,ms=6,label=lab[t])
    th=np.array([int(k) for k in d['errTh']]); et=np.maximum(np.array(list(d['errTh'].values())),FLOOR)
    o=np.argsort(th); th,et=th[o],et[o]; keep=th<th.max()
    b.semilogy(th[keep]-2*d['m'],et[keep],marker=mk[i],color=col,lw=1.2,ms=6)
x=np.array([60,200]); a.loglog(x,2e-1*(x/60.)**-4,'k--',lw=1); a.text(110,4e-2,r'$\propto N_s^{-4}$',fontsize=12)
for ax in (a,b): ax.axhline(1e-3,color='0.6',lw=.8,ls=':'); ax.axhline(1e-4,color='0.6',lw=.8,ls=':')
a.set_xticks([40,60,80,120,160]); a.set_xticklabels(['40','60','80','120','160']); a.minorticks_off()
a.set_xlabel(r'radial points $N_s$ ($R=80$, $b=3$; $h_0\approx 24/N_s$)'); a.set_ylabel(r'relative error $|\delta\chi|/|\chi|$')
b.set_xlabel(r'angular functions minus twice $m$, $N_\theta-2m$'); b.set_ylabel(r'relative error $|\delta\chi|/|\chi|$')
a.set_title('Radial: 4th order, compact stars need 2-3x more',loc='left',fontsize=13)
b.set_title(r'Angular: spectral, enough once $N_\theta\geq 2m+4$',loc='left',fontsize=13)
a.set_ylim(FLOOR/1.5,2); b.set_ylim(FLOOR/1.5,2)
a.text(41,FLOOR*1.3,'below $3\\times10^{-6}$ plotted at floor',fontsize=10,color='0.4')
h,l=a.get_legend_handles_labels(); fig.legend(h,l,loc='lower center',ncol=4,frameon=False,bbox_to_anchor=(0.5,-0.2),fontsize=11)
a.text(0.99,0.97,'diffuse ($C<0.1$, no light ring)',color='#2c6fbb',transform=a.transAxes,ha='right',va='top',fontsize=11)
a.text(0.99,0.89,'compact or light ring',color='#c0392b',transform=a.transAxes,ha='right',va='top',fontsize=11)
out=here.parent/'figures'/'resolution_rule.pdf'; fig.savefig(out); fig.savefig('/tmp/resolution_rule.png',dpi=110)
print(out)

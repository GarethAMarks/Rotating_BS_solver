"""figs.py OUTDIR : quartic_six_spectra.pdf (Re chi against k, energy sign) and quartic_six_convergence.pdf (grid-to-grid change of every matched mode)"""
import sys,numpy as np,pandas as pd,matplotlib; matplotlib.use('Agg')
from matplotlib import rc
import matplotlib.pyplot as plt
rc('text',usetex=True); rc('font',size=14); rc('legend',fontsize=12); rc('text.latex',preamble=r'\usepackage{cmbright}')
plt.rcParams.update({'font.size':14,'legend.fontsize':12,'axes.labelsize':14,'xtick.labelsize':14,'ytick.labelsize':14,'font.family':'sans-serif','font.serif':['Tahoma']})
O=sys.argv[1]; M=pd.read_csv('modes_convergence.csv'); LAM={1:'1000',2:'1000',3:'3000',4:'4000',5:'10^4',6:'10^4'}
ST={1:'q1_L1000_w0.90',2:'q2_L1000_w0.92',3:'q3_L3000_w0.90',4:'q4_L4000_w0.90',5:'q5_L10000_w0.90',6:'q6_L10000_w0.90'}
# large-box modes replace those at R=110 in the sectors where they exist (Re chi < -.006, inside their gap-free range)
W=pd.read_csv('wide_modes.csv'); W['trivial']=0; RES=pd.read_csv('resonances.csv')
def modes(st):
    d=M[(M.star==st)&(M.trivial==0)]; w=W[(W.star==st)&(W.chi_re<-.006)]; key=set(zip(w.k,w.parity))
    return pd.concat([d[[not((k,p) in key and x<-.006) for k,p,x in zip(d.k,d.parity,d.chi_re)]],w])
f,ax=plt.subplots(2,3,figsize=(12.5,7.6),sharey=True)
for m,a in zip(range(1,7),ax.flat):
    d=modes(ST[m])
    for p,dx,mk in (('e',-.13,'o'),('o',.13,'^')):
        for es,c,l,z,s in ((1,'#4477AA','positive energy',2,14),(-1,'#CC3311','negative energy',3,26)):
            q=d[(d.parity==p)&(d.E_sign==es)]; a.scatter(q.k+dx,q.chi_re,s=s,marker=mk,c=c,lw=0,zorder=z)
    q=RES[RES.star==ST[m]]; a.scatter(q.k+q.parity.map(dict(e=-.13,o=.13)),q.re,s=150,marker='o',fc='none',ec='k',lw=1.3,zorder=4)
    a.axhline(0,color='k',lw=.7); a.set_title(r'$m=%d$, $\lambda=%s$'%(m,LAM[m]),fontsize=14,loc='left'); a.grid(color='gainsboro',alpha=.7); a.set_axisbelow(True); a.set_xticks(range(0,int(d.k.max())+1,1 if m<5 else 2)); a.set_ylim(-.062,.047)
from matplotlib.lines import Line2D as L
H=[L([],[],marker='o',ls='',c='#4477AA',label='positive energy'),L([],[],marker='o',ls='',c='#CC3311',label='negative energy'),L([],[],marker='o',ls='',mfc='w',c='k',label='even parity'),L([],[],marker='^',ls='',mfc='w',c='k',label='odd parity'),L([],[],marker='o',ls='',mfc='none',ms=11,c='k',label='resonance')]
for a in ax[1]: a.set_xlabel('$k$')
for a in ax[:,0]: a.set_ylabel(r'$\mathrm{Re}\,\chi/\mu$')
f.tight_layout(rect=(0,.05,1,1)); f.legend(handles=H,loc='lower center',ncol=5,frameon=False,handletextpad=.1); f.savefig(O+'/quartic_six_spectra.pdf',bbox_inches='tight'); f.savefig('/tmp/f1.png',dpi=75)
f,ax=plt.subplots(1,2,figsize=(12.5,4.6),sharey=True); C=['#4477AA','#EE6677','#228833','#AA7700','#66CCEE','#AA3377']
for a,t,l in ((ax[0],'1','(a) coarse to medium grid'),(ax[1],'3','(b) medium to fine grid')):
    for m in range(1,7):
        if 'd_'+t not in M: continue
        q=np.sort(M[(M.star==ST[m])&(M.trivial==0)]['d_'+t].dropna().values)
        if len(q): a.step(np.maximum(q,1e-9),np.arange(1,len(q)+1)/len(q),where='post',color=C[m-1],lw=1.7,label='$m=%d$'%m)
    a.set(xscale='log',xlim=(1e-9,3e-4),xlabel=r'$|\Delta\chi|/\mu$'); a.set_title(l,loc='left',fontsize=14); a.grid(color='gainsboro',alpha=.7)
ax[0].set_ylabel('fraction of modes below'); ax[0].legend(loc='lower right',ncol=2); f.tight_layout(); f.savefig(O+'/quartic_six_convergence.pdf',bbox_inches='tight'); f.savefig('/tmp/f2.png',dpi=75)

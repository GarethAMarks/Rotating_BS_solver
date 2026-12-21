import numpy as np, sys, pickle
sys.path.insert(0,'/home/user/work/res')
from analyse import rows
from props import props, FAM
from bgdiag import bgdiag
def h(r,Ns,R,b): return b/Ns*np.sqrt((R/np.sinh(b))**2+r**2)
BASE={t:((60,2.5) if t in ('p1hw70k0','s1w30k0') else (80,3)) for t in FAM}
res={}
for tag in FAM:
    rr=[r for r in rows if r['tag']==tag]
    if not rr: continue
    P=props(tag); D=bgdiag(rr[0]['bg'])
    if 'dirac' in rr[0]['bg']: P['m']/=2
    ell=min(D['fwhm'],D['edge']); R0,b0=BASE[tag]
    base=[r for r in rr if r['R']==R0 and r['b']==b0]
    nb=8 if P['m']<4 else 12
    if tag.startswith('m3'): nb=12
    lad={r['Ns']:r for r in base if r['Nth']==nb}
    top=[r for r in base if r['Ns']==200]
    ref=top[0]['chi'] if top else max(base,key=lambda r:r['Ns']*r['Nth'])['chi']
    rich=None
    if top and 160 in lad:
        rich=ref+(ref-lad[160]['chi'])*0.694
    best=rich if rich is not None else ref
    thl=sorted([r for r in base if r['Ns']==120],key=lambda r:r['Nth'])
    s=abs(best)
    errNs={Ns:abs(r['chi']-best)/s for Ns,r in sorted(lad.items())}
    nell={Ns:ell/h(D['r_peak'],Ns,R0,b0) for Ns in lad}
    errTh={r['Nth']:abs(r['chi']-thl[-1]['chi'])/s for r in thl}
    print('%-9s m=%.1f w=%.2f C=%.3f R99=%5.1f fmin=%.2f ell=%.2f rpk=%.1f LR=%d best=%.6f%+.6fi (200 vs rich %.0e)'%(tag,P['m'],P['w'],P['C'],P['R99'],D['fmin'],ell,D['r_peak'],P['LR'],best.real,best.imag,abs(ref-best)/s))
    print('   Ns: '+'  '.join('%d(n=%.0f):%.0e'%(Ns,nell[Ns],e) for Ns,e in errNs.items()))
    print('   Nth:'+'  '.join('%d:%.0e'%(k,e) for k,e in errTh.items()))
    res[tag]=dict(P=P,D=D,ell=ell,best=best,errNs=errNs,nell=nell,errTh=errTh,R0=R0,b0=b0,gv={r['Ns']:r['gv'] for r in lad.values()})
pickle.dump(res,open('/home/user/work/res/table.pkl','wb'))

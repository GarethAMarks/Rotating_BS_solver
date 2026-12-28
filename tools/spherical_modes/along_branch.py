"""lowest polar modes l=2,3,4 (and radial fundamental) along the sigma_0=.06 branch: along.py part"""
import sys,json,numpy as np,background,polar_modes as pm
np.seterr(all='ignore'); W=[.85,.8,.75,.7,.65,.6,.55,.5,.45,.4,.35,.31,.28,.264,.249,.2445]; R,st=background.path(.06,7.5,.05,.2445,want=W,verbose=False,tolw=1e-8); out=[]
print('stars',len(st),flush=True)
for b in st:
    if b is None: continue
    row=dict(lapse=float(b['lapse']),w=float(b['w']),M=float(b['M']),Rw=float(b['Rw']),modes={})
    m=b['bg'](np.linspace(1,b['Ro'],3000))[0]; row['C']=float((m/np.linspace(1,b['Ro'],3000)).max())
    for l in (0,2,3,4):
        S=pm.Star(b,l); xs=np.geomspace(3e-4,1.8/b['Rw'],70) if l else np.geomspace(3e-4,.6*(1-b['w']),70); q=np.array([S.logdet(x,real=True)[1] for x in xs]); q=(q/q[0]).real; F=[]
        for j in np.where(q[1:]*q[:-1]<0)[0]:
            a,c,sa=xs[j],xs[j+1],q[j]; D0=S.logdet(xs[0],real=True)[1]
            for _ in range(14):
                z=(a+c)/2
                if (S.logdet(z,real=True)[1]/D0).real*sa>0: a=z
                else: c=z
            z,_,d=S.refine((a+c)/2+0j)
            if np.isfinite(z) and z.imag>-3e-3 and abs(z.real)>1e-4 and not any(abs(z-u)<1e-8 for u in F): F.append(z)
        row['modes'][l]=[[z.real,z.imag] for z in F[:4]]
    out.append(row); print('C %.4f w %.4f'%(row['C'],row['w']),{l:[(round(a,5),float('%.1e'%c)) for a,c in v[:2]] for l,v in row['modes'].items()},flush=True); json.dump(out,open('out/along06.json','w'))

"""Merge the weak-field scans -> weak_field_growth.csv (one row per coupling and sector); thresholds.csv: coupling at which the main
instability band of each sector closes (Im^2 extrapolated linearly to zero from the last two unstable couplings) and what remains above."""
import pandas as pd, numpy as np, glob
D=[]
for f in sorted(glob.glob('scan_*_[abcd].csv')):
    d=pd.read_csv(f); d['scan']=f[5:-4]; d['im_cut']=1e-8 if f.endswith('_d.csv') else 2e-5; D.append(d)
d=pd.concat(D); d['lt']=d.g/4/np.pi; d['lambda_M2']=2*d.g; d.to_csv('weak_field_growth.csv',index=False,float_format='%.8g'); o=open('thresholds.csv','w'); o.write('m,k,lambda_M2_closes\n')
for m in range(1,7):
    e=d[d.m==m]; T={}
    for k in range(1,m+2):
        q=e[(e.k==k)&(e.parity==0)].sort_values(['lt','im_cut']).drop_duplicates('lt'); L,I=q['lt'].values,q.im.values
        fl=[i for i in range(1,len(L)-2) if I[i]>0 and I[i-1]>I[i] and I[i+1]==0 and I[i+2]==0 and I[i-1]>0 and I[max(0,i-3):i+1].min()>0]
        if fl:
            i=fl[-1] if k==2 else fl[-1]; a,b=I[i-1]**2,I[i]**2; T[k]=min(L[i+1],L[i]+b*(L[i]-L[i-1])/(a-b)); o.write('%d,%d,%.4g\n'%(m,k,8*np.pi*T[k]))
    t=max(T.values()); a=e[(e['lt']>t)&(e.scan.str.endswith('d'))].groupby('lt').im.max(); E=e.groupby('lt').E.first()
    if len(a): print(m,{k:round(8*np.pi*v) for k,v in T.items()},'last %.1f'%t,'| dense couplings above:',len(a),'stable:',(a==0).sum(),'max Im/|E| in windows %.2e'%(a/abs(E[a.index])).max(), 'max Im %.1e'%a.max(),'up to lamM2 %.2g'%(8*np.pi*a.index.max()))
    else: print(m,{k:round(8*np.pi*v) for k,v in T.items()})

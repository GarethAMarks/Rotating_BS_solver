"""cmp5.py : the 7000 star, W (R=220) against H (R=260, finer star, grid and basis)"""
import pandas as pd,numpy as np
a=pd.read_csv('f5/ALL_q5_L7000_w0.90_W.csv'); b=pd.read_csv('f5/ALL_q5_L7000_w0.90_fine_H.csv'); r=[]
for (k,p),x in b.groupby(['k','parity']):
    y=a[(a.k==k)&(a.parity==p)]
    for t in x.itertuples():
        if y.chi_re.min()<=t.chi_re<=y.chi_re.max(): r.append((k,p,t.chi_re,t.E_sign,min(abs(y.chi_re+1j*y.chi_im-t.chi_re-1j*t.chi_im))))
r=pd.DataFrame(r,columns='k p re E d'.split()); print(len(r),'median %.1e'%r.d.median(),'max %.1e'%r.d.max()); n=r[r.E<0]; print('neg',len(n),'median %.1e max %.1e'%(n.d.median(),n.d.max())); print(r.sort_values('d').tail(6).to_string()); r=r[r.E!=0]

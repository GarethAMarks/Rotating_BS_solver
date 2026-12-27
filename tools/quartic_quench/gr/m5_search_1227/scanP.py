"""scanP.py K P LO HI [TAGGLOB] : per coupling, conjugate pairs (re, im) and nearest opposite-energy gaps for Re chi in [LO,HI]"""
import pandas as pd,numpy as np,glob,re,sys
k=int(sys.argv[1]);p=sys.argv[2];lo,hi=map(float,sys.argv[3:5]); g=sys.argv[5] if len(sys.argv)>5 else '*'
B={}
for f in glob.glob(f'f5/q5_L*_w0.90_{g}.csv'):
    try: d=pd.read_csv(f)
    except Exception: continue
    d=d[(d.k==k)&(d.parity==p)&(d.residual<1e-7)&d.chi_re.between(lo,hi)&(abs(d.chi_im)<2e-3)]
    if len(d): B.setdefault(int(re.search(r'_L(\d+)_',f)[1]),[]).append(d)
for L in sorted(B):
    d=pd.concat(B[L]); z=(d.chi_re+1j*d.chi_im).values; s=''; seen=[]
    for c in z:
        if c.imag>1e-6 and (abs(z-c.conjugate())<.2*c.imag+1e-8).any() and not any(abs(c-x)<2e-6 for x in seen): seen.append(c); s+=' [%.5f %.1e]'%(c.real,c.imag)
    r=d[abs(d.chi_im)<3e-7]; n=np.unique(r[r.E_sign<0].chi_re.round(7)); q=np.unique(r[r.E_sign>0].chi_re.round(7)); t=[]
    for a in n:
        if t and abs(a-t[-1][0])<2e-6: continue
        u=q[q<a];v=q[q>a]; t.append((a,(a-u.max())*1e4 if len(u) else np.nan,(v.min()-a)*1e4 if len(v) else np.nan))
    print(L,'PAIRS'+s if s else 'none',' | neg '+' '.join('%.5f(-%.1f,+%.1f)'%x for x in t))

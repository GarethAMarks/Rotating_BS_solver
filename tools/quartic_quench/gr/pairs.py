"""pairs.py FILES : complex-conjugate pairs (dynamical resonances) in sweep output, |Im chi| > 2e-7"""
import pandas as pd,sys
for f in sys.argv[1:]:
    D=pd.read_csv(f)
    for (k,p),d in D.groupby(['k','parity']):
        for _,x in d[(d.chi_im>2e-7)&(d.chi_im<5e-3)&(d.residual<1e-7)].iterrows():
            y=d[(abs(d.chi_re-x.chi_re)<3e-6)&(abs(d.chi_im+x.chi_im)<.25*x.chi_im)]
            if len(y) and abs(x.chi_re)>3e-5: print(f.split('/')[-1],k,p,'%.6f'%x.chi_re,'%.2e'%x.chi_im)

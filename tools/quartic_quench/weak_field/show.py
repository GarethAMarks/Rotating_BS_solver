import sys,pandas as pd
for f in sys.argv[1:]:
    d=pd.read_csv(f); print(f, 'max g/4pi',d.g.max()/12.566)
    t=d.assign(col=d.k.astype(str)+'eo'.replace('eo','')+d.parity.map({0:'e',1:'o'}),lam=(d.g/12.566).round(2),x=(d.im*1e4).round(1)).pivot(index='lam',columns='col',values='x'); t=t.loc[:,(t>0).any()]
    t['max']=t.max(axis=1); print(t.to_string())

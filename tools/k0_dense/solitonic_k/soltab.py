"""LaTeX rows: m, k, range of omega with Im chi > 1e-3, largest rate.   usage: soltab.py solitonic_k_dense.csv"""
import csv,sys
T={}
for r in csv.DictReader(open(sys.argv[1])):
    T.setdefault((int(r['m']),int(r['k'])),[]).append((float(r['omega']),float(r['chi_re']),float(r['chi_im'])))
for (m,k),v in sorted(T.items()):
    v.sort(); g=[x for x in v if x[2]>1e-3]; b=max(v,key=lambda x:x[2])
    at=lambda w:min(v,key=lambda x:abs(x[0]-w))
    p=lambda x:'$%.4f%+.4fi$'%(x[1],x[2])
    c=[p(at(w)) if g[0][0]<=at(w)[0]<=g[-1][0] and abs(at(w)[0]-w)<.012 else '' for w in (.90,.80,.70)]
    print('%d & %d & %.3f--%.3f & %.4f (%.3f) & %s\\\\'%(m,k,g[0][0],g[-1][0],b[2],b[0],' & '.join(c)))

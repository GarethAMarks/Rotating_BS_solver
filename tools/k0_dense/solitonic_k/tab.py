import csv,sys
import numpy as np
T={}
for r in csv.DictReader(open(sys.argv[1])):
    T.setdefault((int(r['m']),int(r['k'])),[]).append((float(r['omega']),float(r['chi_re']),float(r['chi_im'])))
W=[float(x) for x in sys.argv[2].split(',')]; nd=int(sys.argv[3])
for (m,k),v in sorted(T.items()):
    v=np.array(sorted(v)); out=[]
    for w in W:
        if v[0,0]-.0005<=w<=v[-1,0]:
            i=np.argmin(abs(v[:,0]-w)); i=np.clip(np.searchsorted(v[:,0],w),2,len(v)-2); s=v[i-2:i+2]
            c=[sum(s[a,q]*np.prod([(w-s[b,0])/(s[a,0]-s[b,0]) for b in range(4) if b!=a]) for a in range(4)) for q in (1,2)]
            out.append('%.2f:~\\mbox{$%.*f%+.*fi$}'%(w,nd,c[0],nd,c[1]))
    print(m,'&',k,'&','; '.join(out)+'\\\\')

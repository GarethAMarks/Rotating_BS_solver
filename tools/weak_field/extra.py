"""growing modes in the new sweeps, against the Newtonian prediction for that sector"""
import csv,glob,collections
from fit import SP
seen=collections.defaultdict(set)
for f in sorted(glob.glob('modes/[spd][0-9].csv')+glob.glob('modes/[pd]f*.csv')):
    for r in csv.DictReader(open(f)):
        if r['parity']!='0' : continue
        l,k=int(r['l']),int(r['k']); z=complex(float(r['re']),float(r['im']))
        if z.imag<3e-3 or float(r['gauge_viol'])>1e-3: continue
        if abs(z)<.03: continue            # displaced translation pair
        d=min(abs(z-x) for kk,p,x,s in SP[l] if kk==k and p==0 and x.imag>1e-3) if any(kk==k and p==0 and x.imag>1e-3 for kk,p,x,s in SP[l]) else 9
        seen[r['matter'],l,k].add((round(1-float(r['omega']),4),round(z.real,4),round(z.imag,4),'ok' if d<.06 else 'EXTRA'))
for K,v in sorted(seen.items()): 
    x=[a for a in sorted(v) if a[3]=='EXTRA']
    if x: print(K,x)
print({K[:2]:sorted({q[2] for q in seen if q[:2]==K[:2]}) for K in seen})

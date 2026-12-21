import re,glob,os
jobs={}
for f in glob.glob('scripts/lane*.txt'):
    for l in open(f):
        p=[x.strip() for x in l.split('|')]
        if len(p)>=6: jobs[p[0]]=p[5]
def parse(fn):
    c=[]
    for l in open(fn):
        m=re.match(r'\s+chi ([+-][\d.]+) ([+-][\d.]+)i\s+gv ([\d.e+-]+)',l)
        if m:
            z=(complex(float(m[1]),float(m[2])),float(m[3]))
            if all(abs(z[0]-y[0])>1e-7 for y in c): c.append(z)
    return c
import sys
for fn in sorted(glob.glob('out/[ru]_*.txt')):
    n=os.path.basename(fn)[:-4]
    if n not in jobs: continue
    t=complex(jobs[n].split(',')[0])
    c=[x for x in parse(fn) if x[1]<0.01 and x[0].real>=-1e-6]
    c.sort(key=lambda x:abs(x[0]-t))
    s=' '.join('%+.6f%+.6fi(%.0e)'%(z.real,z.imag,g) for z,g in c[:2])
    print('%-22s stored %-22s new %s'%(n,jobs[n].split(',')[0],s))

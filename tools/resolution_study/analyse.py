import glob, re, os, numpy as np, json
OUT='/home/user/work/res/out'; B='/mnt/project-files/quasi_radial_modes/data/'
TGT={}
for j in ('jobs1.txt','jobs2.txt','jobs3.txt'):
    for l in open('/home/user/work/res/'+j):
        p=l.split(); TGT[p[0]]=(complex(p[3]),p[1])
def pick(fn,t):
    c=[]
    for l in open(fn):
        m=re.match(r'\s+chi ([+-][\d.]+) ([+-][\d.]+)i\s+gv ([\d.e+-]+)',l)
        if m: c.append((complex(float(m[1]),float(m[2])),float(m[3])))
    if not c: return None
    good=[x for x in c if x[1]<0.05] or c
    return min(good,key=lambda x:abs(x[0]-t))
rows=[]
for fn in sorted(glob.glob(OUT+'/*.txt')):
    b=os.path.basename(fn)[:-4]
    m=re.match(r'(.+?)_(\d+)x(\d+)_R([\d.]+)_b([\d.]+)(.*)',b)
    tag=m[1]; t,bg=TGT[tag]; r=pick(fn,t)
    if r is None: continue
    wall=re.findall(r'# wall (\d+)',open(fn).read())
    rows.append(dict(tag=tag,Ns=int(m[2]),Nth=int(m[3]),R=float(m[4]),b=float(m[5]),chi=r[0],gv=r[1],wall=int(wall[0]) if wall else -1,bg=bg))
if __name__=='__main__':
    for tag in sorted(set(r['tag'] for r in rows)):
        print(tag)
        for r in sorted([r for r in rows if r['tag']==tag],key=lambda r:(r['R'],r['b'],r['Nth'],r['Ns'])):
            print('  %4d x%3d R%5.0f b%.1f  %+.6f%+.6fi gv %.1e  %4ds'%(r['Ns'],r['Nth'],r['R'],r['b'],r['chi'].real,r['chi'].imag,r['gv'],r['wall']))

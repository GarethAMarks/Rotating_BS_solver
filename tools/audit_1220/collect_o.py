import re,glob,csv,sys
stored={}
for r in csv.reader(l for l in open('/mnt/project-files/quasi_radial_modes/data/dirac/dirac_modes.csv') if not l.startswith('#')):
    if r[0]=='m' or r[1]!='0': continue
    stored[(r[0],round(float(r[2]),4))]=complex(float(r[5]),float(r[6]))
tag={'d1':'1/2','d3':'3/2','d5':'5/2','d7':'7/2','d9':'9/2','d11':'11/2'}
rows=[]
for f in sorted(glob.glob('/home/user/aud/out/d*_k0_w*_o6*.txt')):
    n=f.split('/')[-1][:-4]; t,_,w=n.split('_')[:3]; w=float(w[1:])
    ev=[(complex(float(a),float(b)),float(g)) for a,b,g in re.findall(r'chi ([+-][\d.]+) ([+-][\d.]+)i\s+gv ([\d.e+-]+)',open(f).read())]
    ev=[e for e in set(ev) if abs(e[0])>1e-3]
    s=stored.get((tag[t],round(w,4)))
    if not ev: continue
    best=min(ev,key=lambda e:e[1])
    print(f"{n:32s} best {best[0].real:+.6f}{best[0].imag:+.6f}i gv {best[1]:.1e}   stored {s}")

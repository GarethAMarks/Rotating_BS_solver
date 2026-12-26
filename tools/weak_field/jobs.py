"""jobs.py MATTER l1,l2.. w1,w2.. [kmax_extra]: one command line per (star, k), targets = Newtonian growing modes, else lowest negative-Re mode; k=0: fundamental"""
import csv,glob,re,sys
mat,ls,ws=sys.argv[1],[int(x) for x in sys.argv[2].split(',')],[float(x) for x in sys.argv[3].split(',')]
G={('scalar',l):'bg/mini%d/seg/*/profiles/*.dat'%l for l in range(2,7)}; G['scalar',1]='seg/m1u/profiles/*.dat'
G['dirac',0]='bg/d1_up/d1_up/profiles/*.dat'; G['proca',0]='bg/p1_up/p1_up/profiles/*.dat'; G['proca',1]='bg/p2_backgrounds/*/profiles/*.dat'
for l in range(1,6): G['dirac',l]='seg/d%d[uv]/profiles/*.dat'%(2*l+1)
for l in range(2,6): G['proca',l]='bg/p3456/seg/p%d_up/profiles/*.dat'%(l+1)
def sp(l):
    f=sorted(glob.glob('sp/sp_l%d_56_*.csv'%l))[0]
    return [(int(r['k_or_n']),int(r['parity']),complex(float(r['re']),float(r['im'])),int(r['Esign'])) for r in csv.DictReader(open(f)) if r['kind']=='same']
for w0 in ws:
    for l in ls:
        S=[(abs(float(re.search(r' omega=([0-9.eE+-]+)',open(f).readline()).group(1))-w0),f) for f in glob.glob(G[mat,l])]
        d,bg=min(S)
        if d>.0035: print('#',mat,l,w0,'no star',d,file=sys.stderr); continue
        D=sp(l)
        for k in range(0,l+3):
            c=[z for kk,p,z,e in D if kk==k and p==0]
            gr=[z for z in c if z.imag>1e-3]
            if k==0: t=min(z.real for z in c if z.real>1e-3)+0j
            elif gr: t=max(gr,key=lambda z:z.imag)
            else: # mode of the star with negative energy (or Re<0) closest to zero
                r=[z for kk,p,z,e in D if kk==k and p==0 and e<0 and abs(z)>1e-2 and abs(z.real)<.7] or [z for z in c if abs(z)>1e-2]
                t=min(r,key=abs)
            print('%s%d %s %d %d 0 %s'%(mat[0],l,bg,l,k,('%.4f%+.4fj'%(t.real,t.imag))))

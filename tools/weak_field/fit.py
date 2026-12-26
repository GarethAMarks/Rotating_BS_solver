"""fit.py: match every relativistic mode to the Newtonian one and extrapolate chi/(1-omega) = X0 + X1 e + X2 e^2 (e=1-omega) to e=0."""
import csv,glob,re,sys,collections,numpy as np
D='/mnt/project-files/quasi_radial_modes/data/'
def sp(l):
    f=sorted(glob.glob('/home/user/w/sp/sp_l%d_5*.csv'%l))[0]
    return [(int(r['k_or_n']),int(r['parity']),complex(float(r['re']),float(r['im'])),int(r['Esign'])) for r in csv.DictReader(open(f)) if r['kind']=='same']
SP={l:sp(l) for l in range(6)}
P=collections.defaultdict(list)   # (matter,l,k) -> [(e,z,source)]
def add(m,l,k,w,z,src): P[m,l,k].append((1-w,z,src))
EMAX=.062
for f in sorted(glob.glob('/home/user/w/modes/[spdk][0-9].csv')):
    for r in csv.DictReader(open(f)):
        if r['matter']=='dirac' and r['k']=='0' and int(r['l'])>1 and '/k' not in f: continue   # superseded by the square-collocation runs k*.csv
        if r['parity']=='0' and float(r['gauge_viol'])<(4e-3 if r['k']=='0' else 1e-3): add(r['matter'],int(r['l']),int(r['k']),float(r['omega']),complex(float(r['re']),float(r['im'])),'new')
def dense(fn,mat,off,mk,wk='omega'):
    for r in csv.DictReader(x for x in open(fn) if x[0]!='#'):
        w=float(r[wk]); e=1-w
        if e<EMAX: add(mat,int(float(r['m']))-off if off is not None else 0,int(r['k']),w,complex(float(r['chi_re']),float(r['chi_im'] or 0))/e,'dense')
f=D+'weak_field_1226/from_proca_dense/proca_m3to6_omega_above_0.72_partial.csv'
g=glob.glob(D+'weak_field_1226/from_proca_dense/*final*.csv')
dense(g[0] if g else f,'proca',1,None)
for r in csv.DictReader(x for x in open(D+'current/current_modes.csv') if x[0]!='#'):
    w=float(r['omega']); e=1-w
    if e>EMAX or r['eq_sector']!='1' or r['potential'] not in('mini','',"free") or r['matter'] not in('scalar','proca','dirac') : continue
    m=r['m']; mat=r['matter']; l={'scalar':lambda:int(m),'proca':lambda:int(m)-1,'dirac':lambda:(int(m.split('/')[0])-1)//2}[mat]()
    z=complex(float(r['chi_re']),float(r['chi_im'] or 0))/e
    if mat=='dirac': z=complex(-z.real if int(r['k']) else z.real,z.imag)
    add(mat,l,int(r['k']),w,z,'dense')
for x in open(D+'radial_modes_mini.dat'):          # spherical scalar star
    if x[0]!='#':
        v=[float(y) for y in x.split()]; e=1-v[1]
        if e<EMAX: add('scalar',0,0,v[1],complex(v[4]**.5/e,0),'radial')
for w,x in ((.99482907,.41558),(.98972679,.41172)): add('scalar',0,0,w,complex(x,0),'radial')
CUT={(3,2):.018,(4,2):.018,(5,2):.02}      # neighbouring mode close by: chi/(1-omega) is not smooth further out
def follow(mat,l,k,X,tol=.035):
    """points nearest the Newtonian value X, continued from small e outwards"""
    pts=sorted(P.get((mat,l,k),[]),key=lambda t:t[0]); out=[]; last=X; es=[]
    for e in sorted({round(p[0],7) for p in pts}):
        c=[p for p in pts if round(p[0],7)==e and (X.imag<1e-3 or p[1].imag>1e-3)]
        if not c: continue
        b=min(c,key=lambda p:abs(p[1]-last))
        if abs(b[1]-last)<tol: out.append(b); last=b[1]
    return out
def fit(o,cut=.052):
    o=[p for p in o if p[0]<cut]
    if len(o)<3: return None
    o=[p for i,p in enumerate(o) if all(abs(p[0]-q[0])>1e-6 or q[2]=='dense' for q in o[:i])]
    e=np.array([p[0] for p in o]); z=np.array([p[1] for p in o]); d=2
    A=np.vander(e,d+1,increasing=True); c=np.linalg.lstsq(A,z,rcond=None)[0]
    n2=max(3,len(o)//2) if len(o)>5 else 2; c2=np.linalg.lstsq(np.vander(e[:n2],2,increasing=True),z[:n2],rcond=None)[0]
    return c,abs(c[0]-c2[0]),len(o),e.min()
if __name__=='__main__':
    for l in range(6):
        for k in range(l+2):
            c=[z for kk,p,z,s in SP[l] if kk==k and p==0]; G=[z for z in c if z.imag>1e-3]
            if k==0: G=[min(z.real for z in c if z.real>1e-3)+0j]
            for X in G:
                print('l%d k%d Newton %.5f%+.5fi'%(l,k,X.real,X.imag))
                for mat in ('scalar','dirac','proca'):
                    o=follow(mat,l,k,X); r=fit(o,CUT.get((l,k),.052))
                    if r: print('    %-6s n%2d emin %.4f  X0 %.5f%+.5fi  (dev %.1e, fit spread %.0e)  X1 %+.2f%+.2fi'%(mat,r[2],r[3],r[0][0].real,r[0][0].imag,abs(r[0][0]-X),r[1],r[0][1].real,r[0][1].imag))
                    else: print('    %-6s points %d'%(mat,len(o)))

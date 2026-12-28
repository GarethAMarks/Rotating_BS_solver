"""trk.py TAG FIRST LAST NS R RMIX LMAX [STEP]: runs trackP in chunks, resumes after a crash with an extrapolated start value"""
import csv,os,subprocess,sys
import numpy as np
tag,a,b,ns,R,mix,lm=sys.argv[1:8]; a,b=int(a),int(b); st=int(sys.argv[8]) if len(sys.argv)>8 else (1 if b>a else -1)
fn='o/%s.csv'%tag
def done():
    return {int(r['star']):complex(float(r['chi_re']),float(r['chi_im'])) for r in csv.DictReader(open(fn))} if os.path.exists(fn) else {}
old={int(r['background'][-9:-4]):complex(float(r['chi_re']),float(r['chi_im'])) for r in csv.DictReader(open('/mnt/project-files/quasi_radial_modes/data/proca_m1_slow_modes_1226/proca_m1_slow_modes.csv')) if r['source']=='trace' and r['branch']=='k2_spinflip' and 'p1_dn' in r['background']}
fail=0
while fail<8:
    D=done(); todo=[s for s in range(a,b+(1 if st>0 else -1),st) if s not in D]
    if not todo: break
    s=todo[0]; K=sorted([k for k in D if abs(k-s)<=5*abs(st)],key=lambda k:abs(k-s))[:3]
    c=(old[s] if os.environ.get("OLD") or not K else sum(D[k]*np.prod([(s-j)/(k-j) for j in K if j!=k]) for k in K))
    env=dict(os.environ,NS=ns,NTH=str((int(lm)//2)+4),LMAX=lm,EQUIL='1',RMAX=R,BSTR='0',RMIX=mix,FLUX=os.environ.get('FLUX','20,40'),ORDERX='1',OUTDIR='o',OMP_NUM_THREADS='1',MKL_NUM_THREADS='1')
    p=subprocess.run(['/home/user/w/v/bin/python','/home/user/rotating_bs_solver/tools/k0_dense/proca_slow/trackP.py',tag,'2','%.9f%+.9fj'%(c.real,c.imag)]+['bg/p1_dn/profiles/bs2d_%05d.dat'%x for x in todo[:12]],env=env,stdout=open(tag+'.out','a'),stderr=subprocess.STDOUT)
    if len(done())==len(D): fail+=1

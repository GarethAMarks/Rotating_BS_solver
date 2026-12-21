"""Resolution ladder: run eig_spec.py over (Ns,Nth,R,b) for a set of stars, one job per subprocess.
usage: ladder.py jobsfile nworkers ; each job line: tag bg kaz target Ns Nth R b [ENV=val ...]
Writes out/<tag>_<Ns>x<Nth>_R<R>_b<b>.txt (stdout of eig_spec)."""
import sys, os, subprocess, time
from concurrent.futures import ThreadPoolExecutor
EIG='/home/user/rotating_bs_solver/tools/eig_spec.py'; PY='/tmp/pv/bin/python'
OUT='/home/user/work/res/out'
def run(line):
    p=line.split(); tag,bg,kaz,tgt,Ns,Nth,R,b=p[:8]; extra=dict(x.split('=') for x in p[8:])
    fn='%s/%s_%sx%s_R%s_b%s%s.txt'%(OUT,tag,Ns,Nth,R,b,''.join('_%s%s'%kv for kv in extra.items()))
    if os.path.exists(fn) and 'chi' in open(fn).read(): return
    env=dict(os.environ, KAZ=kaz, RMAX=R, BSTR=b, NEV=extra.pop('NEV','4'), PF='1' if kaz=='0' else '0', OMP_NUM_THREADS='2', MKL_NUM_THREADS='2')
    env.update(extra)
    t=time.time()
    with open(fn+'.tmp','w') as f:
        r=subprocess.run([PY,EIG,bg,Ns,Nth,tgt],env=env,stdout=f,stderr=subprocess.STDOUT)
    with open(fn+'.tmp','a') as f: f.write('# wall %.0f rc %d\n'%(time.time()-t,r.returncode))
    os.rename(fn+'.tmp',fn)
jobs=[l for l in open(sys.argv[1]) if l.strip() and not l.startswith('#')]
with ThreadPoolExecutor(int(sys.argv[2])) as ex: list(ex.map(run,jobs))

"""Flux rates of the dilute stars on grids scaled to each star.  env BD=<folder of bgf/ with the re-solved backgrounds>  dilute.py LO HI TAG NSFAC RFAC AFAC [EVERY]"""
import csv,glob,os,re,subprocess,sys
import numpy as np
lo,hi=float(sys.argv[1]),float(sys.argv[2]); tag=sys.argv[3]; nf,rf,af=[float(x) for x in sys.argv[4:7]]; every=int(sys.argv[7]) if len(sys.argv)>7 else 1
S=[r for r in csv.DictReader(open('/mnt/project-files/quasi_radial_modes/data/proca_m1_slow_modes_1226/proca_m1_slow_modes.csv')) if r['source']=='trace' and r['branch']=='k2_spinflip']
W=np.array([(float(r['omega']),float(r['chi_re'])) for r in S]); W=W[np.argsort(W[:,0])]; e=1-W[:,0]
y=np.log(-W[:,1]/e**2)
L=[]
for f in glob.glob('bgf/%s/profiles/*.dat'%os.environ['BD']):
    w=float(re.search(r' omega=([0-9.eE+-]+)',open(f).readline()).group(1)); n=int(f[-9:-4])
    if lo<=w<=hi: L.append((w,f))
for w,f in sorted(L)[::every]:
    x=1-w; c=-(.87*x*x if w>.992 else x*x*np.exp(np.interp(w,W[:,0],y)))
    R=max(100,14/abs(c)*rf); a=min(max(.4,1.0*(x/.15)**-.6*.8),7)*af; q=max(3/R,.0) if R>150 else .1
    if x>.15: q=max(q,.02)
    Ns=int(280*nf)
    env=dict(os.environ,NS=str(Ns),NTH=os.environ.get('NT','8'),LMAX=os.environ.get('LM','8'),EQUIL='1',RMAX='%.6g'%R,BSTR='0',RMIX='%.3g,%.3g'%(a,q),FLUX='%.5g,%.5g'%(max(.12*R,20),max(.35*R,40)),SHIFT='%.1g'%min(1e-4,abs(c)*.02),OUTDIR='o',OMP_NUM_THREADS='1',MKL_NUM_THREADS='1',BC='1' if x>9 else '0')
    out=subprocess.run(['/home/user/w/v/bin/python','/home/user/rotating_bs_solver/tools/k0_dense/proca_slow/trackP.py',tag,'2','%.12f'%c,f],env=env,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True).stdout
    print(env['RMIX'],out.strip()[-230:],flush=True)

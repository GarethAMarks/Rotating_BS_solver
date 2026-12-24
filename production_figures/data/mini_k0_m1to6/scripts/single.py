"""single.py tag seg i0 i1 step c2file.. : chi at each star alone, target from a chi^2(omega) line through (w1,c1),(w2,c2)"""
import sys,glob,re,os,subprocess,cmath
tag,seg,th,w1,q1,w2,q2=sys.argv[1:8]; w1,q1,w2,q2=map(float,(w1,q1,w2,q2)); last=9
for f in sorted(glob.glob('seg/%s/profiles/*.dat'%seg)):
    w=float(re.search(r' omega=([0-9.eE+-]+)',open(f).readline()).group(1))
    if abs(w-last)<float(th)-1e-9: continue
    last=w; q=q1+(q2-q1)*(w-w1)/(w2-w1); c=cmath.sqrt(q)
    e=dict(os.environ,OUTDIR='modes',NS='120',NTH='16',LMAX='24',RMAX='60',BSTR='4',NK0='45')
    subprocess.call(['v/bin/python','/home/user/rotating_bs_solver/tools/k0_dense/followL.py','%s_%.4f'%(tag,w),'0',str(c),f],env=e)

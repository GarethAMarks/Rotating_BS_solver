"""lane.py m start stop c0 R tag Ns Nth b : follow the k=0 fundamental over the dense stars of family m from omega=start to stop"""
import sys,os,re,glob,subprocess
m,a,b,c0,R,tag,Ns,Nth,bs=sys.argv[1:10]; a,b=float(a),float(b)
S={}
for f in sorted(glob.glob('seg/m%s_*/profiles/*.dat'%m)):
    if '_c/' in f and m=='2': continue
    w=float(re.search(r' omega=([0-9.eE+-]+)',open(f).readline()).group(1)); S.setdefault(round(w,6),f)
ws=sorted(w for w in S if min(a,b)-1e-7<=w<=max(a,b)+1e-7)
if b<a: ws=ws[::-1]
th=float(os.environ.get('THIN','0')); keep=[]
for w in ws:
    if not keep or abs(w-keep[-1])>=th-1e-9: keep.append(w)
if a==0:   # turning-point leg: order by step, thin by phi_max
    import numpy as np
    fs=sorted(glob.glob('seg/m2_c/profiles/*.dat')); S={}; keep=[]; last=-1
    for f in fs:
        p=max(float(l.split()[8]) for l in open(f) if l[0]!='#' and l.strip())
        if p-last>=th: S[f]=f; keep.append(f); last=p
    print(len(keep))
e=dict(os.environ,LMAX=(sys.argv[10] if len(sys.argv)>10 else "0"),NK="14",NK0="45",OUTDIR='modes',NS=Ns,NTH=Nth,RMAX=R,BSTR=bs,PYTHONPATH='/home/user/rotating_bs_solver/tools')
sys.exit(subprocess.call(['v/bin/python','/home/user/rotating_bs_solver/tools/k0_dense/followL.py',tag,'0',c0]+[S[w] for w in keep],env=e,stdout=open('modes/%s.log'%tag,'a'),stderr=subprocess.STDOUT))

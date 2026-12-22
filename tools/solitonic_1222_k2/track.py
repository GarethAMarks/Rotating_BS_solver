"""track.py M "w1 w2 ..." w0:chi0 [Ns Nth]: follow a k=2 branch along solitonic family M (bg/smM_wX), undamped.
Each step targets the linear extrapolation of the last two points; picks nearest eigenvalue with gv<GVMAX."""
import sys,os,subprocess,re
M=sys.argv[1]; ws=sys.argv[2].split(); w0,c0=sys.argv[3].split(':'); chi=[complex(c0)]; Ns=sys.argv[4] if len(sys.argv)>4 else '120'; Nth=sys.argv[5] if len(sys.argv)>5 else '16'
K=os.environ.get('KAZ','2'); tag=os.environ.get('TAG','b'); GV=float(os.environ.get('GVMAX','1e-3'))
env=dict(os.environ,KAZ=K,GSRC='0',DAMP='0',ORD='6',MAXIT='100',NEV='6',RMAX='60',BSTR='3',OMP_NUM_THREADS='2',MKL_NUM_THREADS='2')
D='/home/user/sol'; res=open(f'{D}/out/track_{tag}_m{M}_k{K}.txt','a')
prevw=[float(w0)]
for w in ws:
    pred=chi[-1] if len(chi)<2 else chi[-1]+(chi[-1]-chi[-2])*(float(w)-prevw[-1])/(prevw[-1]-prevw[-2])
    bg=f'{D}/bg/sm{M}_w{w}/bs2d.dat'
    out=subprocess.run(['/tmp/pv/bin/python','/home/user/rotating_bs_solver/tools/eig_spec.py',bg,Ns,Nth,f'{pred.real:.5f}{pred.imag:+.5f}j'],env=env,capture_output=True,text=True).stdout
    open(f'{D}/out/trk_{tag}_m{M}_k{K}_w{w}.txt','w').write(out)
    ev=[(complex(float(a),float(b)),float(g)) for a,b,g in re.findall(r'chi ([+-][\d.]+) ([+-][\d.]+)i\s+gv ([\d.e+-]+)',out)]
    ok=[(abs(c-pred),c,g) for c,g in ev if g<GV]
    if not ok: res.write(f'{w} pred {pred:.5f} NONE\n'); res.flush(); break
    d,c,g=min(ok,key=lambda x:x[0])
    res.write(f'{w} chi {c.real:+.6f} {c.imag:+.6f}i gv {g:.1e} dev {d:.4f} pred {pred:.5f}\n'); res.flush()
    if d>0.6*abs(pred)+0.02: res.write('  large deviation: stop\n'); break
    chi.append(c); prevw.append(float(w))

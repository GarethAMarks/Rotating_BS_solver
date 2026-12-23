"""survey.py NAME bg.dat klist [parities] : every low-frequency mode of each sector of one GR star, from Krylov sweeps at a set of shifts.
env as follow.py + NK, SHIFTS (comma list). Appends growing modes and a one-line summary per sector to OUTDIR/survey.csv, all modes to survey_all.txt"""
import sys,os,time
import sys,os; _t=os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','..'); sys.path[:0]=[os.path.join(_t,'open_problems_1223'),_t]
from follow import *
from gauge_content import fit
name,bg=sys.argv[1:3]; ks=[int(x) for x in sys.argv[3].split(',')]; pars=sys.argv[4] if len(sys.argv)>4 else 'eo'
sh=[complex(x) for x in E('SHIFTS','-0.05+0.004j,-0.015+0.004j,0.02+0.004j').split(',')]; nk=int(E('NK','60')); OUT=E('OUTDIR','.')
G=SpectralGrid(Ns=int(E('NS')),Nth=int(E('NTH')),R=float(E('RMAX')),b=float(E('BSTR')),order=6); tag='Ns%d Nth%d R%g b%g'%(G.Ns,G.Nth,G.R,G.b)
for k in ks:
    for p in pars:
        os.environ['EQ']='1' if p=='e' else '-1'; t=time.time(); P,A=load(bg,G,k); all_=[]
        for s0 in sh:
            S=Shifted(*A,s0)
            for s,W,res in S.pairs(nk=nk,loose=True):
                if res>2e-2 or any(abs(s-x[0])<1e-4+.02*abs(s.imag) and res>=x[1] for x in all_): continue
                all_=[x for x in all_ if not abs(s-x[0])<1e-4]; U=P.to_physical(W)
                all_.append((s,res,np.linalg.norm(U[10*G.n:])/np.linalg.norm(U),gauge_violation(P,U,s,rmax=30),W))
            del S
        with open(OUT+'/survey_all.txt','a') as f:
            for s,res,mt,gv,W in sorted(all_,key=lambda x:x[0].real): f.write('%s k%d%s %s chi %+.7f %+.7fi res %.0e matter %.2f gv %.1e\n'%(name,k,p,tag,s.real,s.imag,res,mt,gv))
        # clean modes: matter present, small gauge violation, converged
        cl=[x for x in all_ if x[3]<1e-2 and not (k==1 and abs(x[0])<2.5e-3)]; gr=sorted([x for x in cl if x[0].imag>4e-5 and (x[1]<2e-3 or x[0].imag>1.5e-3)],key=lambda x:-x[0].imag)[:4]; o=[]
        for s,res,mt,gv,W in gr:
            for _ in range(2):                             # polish with a shift on the mode
                S=Shifted(*A,s+2e-4j); q=S.pairs(W,s,nk=24,loose=True); del S
                j=min(range(len(q)),key=lambda i:abs(q[i][0]-s)); s,W,res=q[j]
                if res<1e-6: break
            U=P.to_physical(W); gv=gauge_violation(P,U,s,rmax=30); mis=fit(P,U,s,30.)[0] if s.imag>3e-5 else 0
            o.append('%+.6f%+.6fi(res %.0e gv %.0e mis %.2f)'%(s.real,s.imag,res,gv,mis))
        STOP=E('STOP') and any(x[0].imag>4e-5 for x in gr)
        line='%s k%d%s %s | %d clean modes, Re %.3f..%.3f | growing: %s'%(name,k,p,tag,len(cl),min([x[0].real for x in cl]+[0]),max([x[0].real for x in cl]+[0]),'; '.join(o) or 'none')
        open(OUT+'/survey.txt','a').write(line+'\n'); print(line,'%.0fs'%(time.time()-t),flush=True)
        if STOP: sys.exit()

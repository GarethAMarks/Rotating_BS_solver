"""survey.txt -> gr_survey.csv (one row per star, sector: strongest growing mode, 0 = none above 4e-5), with M, omega, lambda M^2."""
import re,csv,os
E=re.compile(r'(q(\d)_L(\d+)_w0(\.\d+)) k(\d)([eo]) Ns(\d+) Nth(\d+) R(\S+) b(\S+) \| (\d+) clean modes, Re (\S+?)\.\.(\S+) \| growing: (.*)')
G=re.compile(r'([+-]\d\.\d+)\+(\d\.\d+)i\(res (\S+) gv (\S+) mis (\S+)\)'); R={}
for l in open('out/survey.txt'):
    m=E.match(l)
    if not m: continue
    d=m[1]+'/families2d.dat'; d=d if os.path.exists(d) else '/home/user/work/fam/runs/quart2_w0.92/families2d.dat'; M=float(open(d).read().split('\n')[-2].split()[4])
    g=[x for x in G.findall(m[14])]; note=''
    if g and float(g[0][4])<.05: note='pure gauge mode %s i, not physical'%g[0][1]; g=[]
    x=g[0] if g else ('','0','','',''); L=int(m[3])
    R[(int(m[2]),L,int(m[5]),m[6],int(m[7]))]=[m[2],L,'0'+m[4],'%.4f'%M,'%.0f'%(L*M*M),m[5],m[6],m[7],m[8],m[9],m[10],m[11],m[12],m[13],*x,note]
w=csv.writer(open('gr_survey.csv','w')); w.writerow('m,lam,omega,M,lambda_M2,k,parity,Ns,Nth,Rmax,b,n_modes,re_min,re_max,re,im,residual,gauge_viol,gauge_misfit,note'.split(','))
for k in sorted(R): w.writerow(R[k])

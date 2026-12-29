"""light-ring trapped modes at large l: light_ring_modes.py STAR l1,l2.. : axial by complex Newton, then polar from the axial value"""
import sys,os,polar_modes as pm; star,ls=sys.argv[1],sys.argv[2]; sys.argv=['axial.py',star,'1','']
src=open(os.path.join(os.path.dirname(os.path.abspath(__file__)),'axial.py')).read(); i=src.index("for l in [int"); exec(src[:i]); j=src.index("    def integ("); k=src.index("    c=np.linspace") if "    c=np.linspace" in src else src.index("    OM=float"); import time
Oi,Oo=[np.exp(b['bg'](x)[1])/x for x in b['LR']]; body=src[j:k].replace('s=np.maximum(abs(y),abs(z))','s=np.maximum(abs(y),abs(z)).max()').replace("\n    ","\n")[4:]
for l in [int(x) for x in ls.split(',')]:
    t=time.time(); L=l*(l+1); V=A*(L/rr**2-6*m/rr**3+8*np.pi*U); S=pm.Star.__new__(pm.Star); S.Rm,S.M0,S.l,S.L,S.w=Rm,b['M'],l,L,b['w']; S.set_zerilli(); exec(body)
    k_=(l+.5)*(Oi+(Oo-Oi)*np.linspace(.15,1.05,10))-2e-5j; e=1e-6
    for _ in range(18):
        kk=np.concatenate([k_,k_+e,k_-e]); y,z,N=integ(kk); la=np.array([lamrw(S,v)[0] for v in kk]); D=(z-la*y).reshape(3,-1); st=D[0]/((D[1]-D[2])/2/e); cap=.08*(l+.5)*(Oo-Oi); st=np.where(abs(st)<cap,st,cap*st/abs(st)); k_=k_-st
    y,z,N=integ(k_.real); T=np.array([lamrw(S,v)[1] for v in k_.real]); fl=-(T*abs(y)**2/2/N).real; A_=[]
    for a,s_,f_ in sorted(zip(k_,abs(st),fl),key=lambda q:q[0].real):
        if s_<1e-8 and not any(abs(a-x[0])<1e-8 for x in A_): A_.append((a,f_))
    print(star,'l',l,'window %.5f-%.5f'%((l+.5)*Oi,(l+.5)*Oo),'axial',[(round(a.real,7),float('%.2e'%a.imag),float('%.2e'%f)) for a,f in A_],flush=True)
    P=pm.Star(b,l); Q=[]
    for a,f in A_:
        q=P.refine(a,it=30) if l<=80 or os.environ.get('POL') else (np.nan,); 
        if np.isfinite(q[0]) and q[2]<1e-10 and not any(abs(q[0]-x)<1e-9 for x in Q): Q.append(q[0]); 
    print('    polar',[(round(q.real,7),float('%.2e'%q.imag)) for q in Q],'%.0f s'%(time.time()-t),flush=True)
    json.dump(dict(star=star,l=l,axial=[[a.real,a.imag,float(f)] for a,f in A_],polar=[[q.real,q.imag] for q in Q]),open('out/tr_%s_l%d.json'%(star,l),'w'))

"""purely (or nearly) imaginary growing modes: winding of det A around Re in [-.004,.004], Im in [.0015,.4], all l of one star"""
import sys,pickle,json,numpy as np,polar_modes as pm
from background import Tab
np.seterr(all='ignore'); n=sys.argv[1]; b=pickle.load(open(n+'.pkl','rb')); out={}
for l in [int(x) for x in sys.argv[2].split(',')]:
    S=pm.Star(b,l); h=1e-3; TT=-np.angle(S.logdet(h+.1j)[1]/S.logdet(-h+.1j)[1])/2/h; D=lambda z:S.logdet(z)[1]*np.exp(1j*z.real*TT)
    def seg(p,q,fp,fq):
        d=np.angle(fq/fp); m=(p+q)/2
        if abs(q-p)<1e-9: return d
        f=D(m); d1,d2=np.angle(f/fp),np.angle(fq/f)
        return d if max(abs(d),abs(d1),abs(d2))<.8 and abs(d1+d2-d)<1e-6 else seg(p,m,fp,f)+seg(m,q,f,fq)
    y=np.geomspace(.0015,.4,14); P=np.concatenate([-.004+1j*y[::-1],np.linspace(-.004,.004,5)[1:]+1j*y[0],.004+1j*y[1:],np.linspace(.004,-.004,3)[1:]+1j*y[-1]]); f=[D(z) for z in P]
    c=sum(seg(P[i],P[i+1],f[i],f[i+1]) for i in range(len(P)-1))/2/np.pi; out[l]=c
print(n,{l:round(c,3) for l,c in out.items()},flush=True); json.dump(out,open('out/im_%s.json'%n,'w'))

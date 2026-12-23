import sys,time; sys.path.insert(0,'.')
from gpp import *
np.set_printoptions(precision=6,linewidth=160)
s=Star(1,Nr=44,Nl=9,R=90.); c,E=s.background(0.,verbose=True)
for m in (1,2,3):
    s=Star(m,Nr=44,Nl=9,R=90. if m<3 else 130.); s.background(0.); print('m',m,'E',s.E)
    for k in range(1,m+4):
        t=time.time(); w,neg=s.bdg(k,0); i=np.argsort(-w.imag)[:2]; print(' k',k,w[i],'neg',neg,'%.0fs'%(time.time()-t))
s=Star(1,Nr=44,Nl=9,R=90.); c=E=None
for gl in (0,2,4,5,5.4,5.7,6.2,6.6,6.8,8):
    c,E=s.background(4*np.pi*gl,c,E); print('lam',gl,'E',E,[ '%.5f'%s.bdg(k,0)[0].imag.max() for k in (1,2,3)])

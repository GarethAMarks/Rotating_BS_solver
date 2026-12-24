import sys,numpy as np
for f in sys.argv[1:]:
    h=open(f).readline(); w=float(h.split('omega=')[1].split()[0]); a=np.loadtxt(f); r,th,F,l,W=a[:,2],a[:,3],a[:,4],a[:,5],a[:,7]
    g=-F+l*np.sin(th)**2*W**2/F; i=g.argmax(); N=int(a[:,0].max())+1,int(a[:,1].max())+1
    k=(r>.05*r[a[:,8].argmax()])&(r<4*r[a[:,8].argmax()]); j=np.where(k)[0][g[k].argmax()]
    e=r[(g>0)&(th>th.max()-1e-9)] if (g>0).any() else []
    print('%-42s w %.5f %s max g_tt %+.4f at r %.2f th %.2f | r(phi max) %.2f'%('/'.join(f.split('/')[-2:-1]) or f,w,N,g[j],r[j],th[j],r[a[:,8].argmax()]),'ergo r %.2f-%.2f'%(min(e),max(e)) if len(e) else '')

import numpy as np
def bgdiag(bs):
    hdr=[l for l in open(bs) if l.startswith('# i j')][0][2:].split()
    A=np.loadtxt(bs); r,th,f=A[:,2],A[:,3],A[:,4]
    mat=(A[:,8:]**2).sum(1)
    i=np.argmin(f); out=dict(fmin=f[i], r_fmin=r[i])
    # FWHM of matter density along the ray through its maximum
    j=np.argmax(mat); ray=np.isclose(th,th[j]); rr,mm=r[ray],mat[ray]; o=np.argsort(rr); rr,mm=rr[o],mm[o]
    above=rr[mm>=0.5*mm.max()]
    # inner/outer edges by interpolation-free estimate
    k=np.argmax(mm); ro,mo=rr[k:],mm[k:]/mm[k]
    r90=np.interp(0.9,mo[::-1],ro[::-1]); r10=np.interp(0.1,mo[::-1],ro[::-1])
    out.update(edge=r10-r90, r10=r10)
    out.update(r_peak=r[j], th_peak=th[j], fwhm=above.max()-above.min(), r_out=above.max(), cols=hdr[8:])
    return out
if __name__=='__main__':
    import sys
    for b in sys.argv[1:]: d=bgdiag(b); print(b.split('/')[-2], {k:(round(float(v),3) if k!='cols' else v) for k,v in d.items()})

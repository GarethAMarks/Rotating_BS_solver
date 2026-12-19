import numpy as np, os
B='/mnt/project-files/quasi_radial_modes/data/'; W='/home/user/work/res/'
FAM={'d1w90k0':(B+'dirac/backgrounds/d1_w0.90',.90),'d1w80k0':(B+'dirac/backgrounds/d1_w0.80',.80),
 'd3w90k2':(B+'dirac/backgrounds/d3_w0.90',.90),'d3w65k0':(B+'dirac/backgrounds/d3_w0.65',.65),
 'd9w65k0':(B+'dirac/backgrounds/d9_w0.65',.65),'d11w75k2':(B+'dirac/backgrounds/d11_w0.75',.75),
 'p1w90k0':(W+'props/p1_w0.90',.90),'p1hw70k0':(W+'props/p1hr_w0.70',.70),
 'm1w80k0':(W+'sbg/mini1',.80),'m1w90k0':(W+'sbg/mini1w90',.90),'m1w90k2':(W+'sbg/mini1w90',.90),
 'm3w66k0u':(W+'sbg/mini3',.66),'s1w30k0':(W+'sbg/sol1',.30)}
def props(tag):
    d,w=FAM[tag]; f=d+'/families2d.dat'
    if not os.path.exists(f): return None
    hdr=[l for l in open(f) if l.startswith('# kappa')][0][2:].split()
    A=np.loadtxt(f,ndmin=2); i=np.argmin(abs(A[:,1]-w)); r=dict(zip(hdr,A[i]))
    m=[l for l in open(f)][0].split('m=')[1].split()[0]
    return dict(m=float(m),w=r['omega'],M=r['mass_komar'],R99=r['R99_K'],C=r['C_K'],JM2=abs(r['J_over_M2']),LR=int(r.get('light_rings',-1)),ergo=r.get('ergo_gtt_max',np.nan),phimax=r['phi_max'])
if __name__=='__main__':
    for t in FAM: print(t,props(t))

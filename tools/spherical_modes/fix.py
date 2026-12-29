"""re-solve every stored mode whose last Newton step exceeded 1e-9, on a finer grid"""
import json,glob,pickle,numpy as np,polar_modes as pm; from background import Tab
np.seterr(all='ignore'); n=0
for f in sorted(glob.glob('out/*_l*.json')):
    g=f.split('/')[1]
    if g[:3] in ('cnt','hi_','tr_'): continue
    d=json.load(open(f)); ch=False
    for m in d['modes']:
        if m[6]<1e-9: continue
        S=pm.Star(pickle.load(open(d['star']+'.pkl','rb')),d['l'],scale=.6); ok=False
        for dz in (0,1e-5,-1e-5j,-1e-5):
            z,_,s=S.refine(m[0]+dz,it=25)
            if np.isfinite(z) and s<1e-10 and abs(z-m[0])<2e-4: ok=True; break
        print(g,m[0],m[1],m[6],'->',z if ok else 'NOT FIXED',s,flush=True)
        if ok: m[0],m[1],m[2],m[6]=z.real,z.imag,float('nan'),float(s); ch=True
    if ch: json.dump(d,open(f,'w'))
print('done')

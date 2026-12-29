"""tables from the raw json files: spherical_modes.csv (every mode), spherical_counts.csv, spherical_stars.csv"""
import json,glob,csv,pickle,sys
import numpy as np; from background import Tab
S0=dict(a08=.08,u08=.08,a06=.06,b06=.06,n06=.06,a04=.04,b04=.04,n04=.04,a03=.03)
with open('spherical_stars.csv','w',newline='') as F:
    w=csv.writer(F); w.writerow('star,sigma0,sigma_solver,A0,phi_c_solver,omega,M,Q,C_max,central_lapse_e,R_half,r_LR_inner,r_LR_outer,comment'.split(','))
    for n,s in S0.items():
        b=pickle.load(open(n+'.pkl','rb')); lr=list(b['LR'])+[0,0]
        w.writerow([n,s,'%.10f'%b['sig'],'%.7f'%(b['phic']*2**.5),'%.7f'%b['phic'],'%.9f'%b['w'],'%.6f'%b['M'],'%.4f'%b['Q'],'%.4f'%b['C'],'%.5f'%np.exp(b['bg'](np.array(1e-6))[1]),'%.4f'%b['Rw'],'%.4f'%lr[0],'%.4f'%lr[1],{'a':'light rings, stable branch','b':'light rings just formed, stable branch','n':'no light ring, stable branch','u':'past the mass maximum (control)'}[n[0]]])
R=[]
for f in sorted(glob.glob('out/*_l*.json')):
    d=json.load(open(f)); g=f.split('/')[1]
    if g.startswith('cnt') : continue
    if g.startswith('tr_'):
        R+=[[d['star'],d['l'],'axial',x[0],x[1],'light-ring trapped'] for x in d['axial']]+[[d['star'],d['l'],'polar',x[0],x[1],'light-ring trapped'] for x in d['polar']]
    elif g.startswith('hi_'): R+=[[d['star'],d['l'],'polar',x[0],x[1],'scalar-radiating range' if d['X0']>.86 else ''] for x in d['modes']]
    elif d.get('scale',1)==1: R+=[[d['star'],d['l'],'polar',x[0],x[1],''] for x in d['modes']]
R.sort(key=lambda x:(x[0],x[1],x[2],x[3])); 
with open('spherical_modes.csv','w',newline='') as F:
    w=csv.writer(F); w.writerow(['star','l','parity','Re_chi','Im_chi','note']); last=None
    for x in R:
        if last and x[:3]==last[:3] and abs(x[3]-last[3])<1e-8: continue
        w.writerow(x[:3]+['%.10f'%x[3],'%.4e'%x[4] if abs(x[4])>1e-15 else '0',x[5]]); last=x
with open('spherical_counts.csv','w',newline='') as F:
    w=csv.writer(F); w.writerow('star,l,Re_max,Im_min,Im_max,growing_modes,narrow_modes_counted,narrow_modes_found'.split(','))
    for f in sorted(glob.glob('out/cnt_*.json')):
        d=json.load(open(f)); 
        try: e=json.load(open('out/%s_l%d.json'%(d['star'],d['l'])))
        except Exception: e={}
        w.writerow([d['star'],d['l'],d['X'],d['DEL'],'%.4f'%d['Y'],int(round(d['count'])),int(round(e.get('strip',-1))),e.get('found_in_strip',-1)])
mx={}
for x in R:
    if x[1]>1 and x[0]!='u08': mx.setdefault((x[0],x[1]),[]).append(x[4])
print(len(R),'modes; largest Im chi for l>=2:',max(max(v) for v in mx.values())); print({k:'%.1e'%max(v) for k,v in mx.items() if k[0][0]=='a'})

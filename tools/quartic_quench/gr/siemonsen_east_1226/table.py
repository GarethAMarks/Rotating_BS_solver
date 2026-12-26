import glob,csv,re
D='/mnt/project-files/quasi_radial_modes/data/quartic_quench/siemonsen_east_1226/'
g='/home/user/work/quench/gr/'
out=[]
for L in [50,100,110,120,133,140,144,148,152,156,160,200,300,500,1000]:
    b=open(g+f'se1_L{L}_w0.897/families2d.dat').read().split('\n'); b=[x for x in b if x.strip()][-1].split(); M=float(b[3]); J=float(b[10]); CK=float(b[13])
    for k in (1,2):
        best=None
        for f in glob.glob(g+f'se/se1_L{L}_w0.897_[RSXY]_{k}e.csv'):
            for r in csv.DictReader(open(f)):
                x=float(r['chi_re']);y=float(r['chi_im'])
                if float(r['residual'])<1e-6 and float(r['matter'])<.5 and x<-1e-3 and y>1e-12 and (y>1e-3 or r['E_sign']=='-1') and float(r['gauge_viol'])<1e-3:
                    if best is None or float(r['Rmax'])>best[2] : best=(x,y,float(r['Rmax']),r['im_from_flux'],r['E_sign'])
        if best:
            x,y,R,fl,E=best; kind='strong' if y>1e-3 else 'slow_negative_energy'
            out.append([L if L!=133 else 133.2,'0.897',f'{M:.4f}',f'{J:.4f}',f'{CK:.4f}',k,kind,x,f'{y:.4e}',fl if kind!='strong' else '',int(R),f'{y*M:.3e}',f'{1/(y*M):.3g}'])
        else: out.append([L if L!=133 else 133.2,'0.897',f'{M:.4f}',f'{J:.4f}',f'{CK:.4f}',k,'none']+['']*6)
w=csv.writer(open(D+'table.csv','w')); w.writerow('lambda_over_mu2,omega,muM,J_over_M2,C_K,k,kind,chi_re,chi_im,im_from_flux,Rmax,M_chi_im,efold_time_over_M'.split(',')); w.writerows(out)
for r in out: print(*r)

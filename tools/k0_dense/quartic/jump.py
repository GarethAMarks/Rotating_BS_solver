"""Print every branch from its csv files in star order with omega; flag jumps (deviation from the cubic through neighbours) and weak overlaps."""
import csv,glob,re,sys
import numpy as np
for key in sys.argv[1:]:
    m,br=key.split('_',1); T={int(r['n']):float(r['omega']) for r in csv.DictReader(open('fam/%s/stars.csv'%m))}
    R={}
    for f in sorted(glob.glob('modes/%s_?.csv'%key)):
        for r in csv.DictReader(open(f)): R.setdefault(int(float(r['omega'])),[]).append((complex(float(r['chi_re']),float(r['chi_im'])),float(r['gauge_viol']),float(r['overlap']),f[-5]))
    N=sorted(R); 
    ov=[(n,abs(R[n][0][0]-R[n][1][0])) for n in N if len(R[n])>1]
    if not N: continue
    print(key,len(N),'stars omega %.4f..%.4f'%(T[N[0]],T[N[-1]]),'zone overlaps',['%d %.1e'%x for x in ov])
    st=max(1,len(N)//14)
    for n in N[::st]+[N[-1]]: c=R[n][-1]; print('  %d %.4f %s %+.6f%+.6fi gv %.0e ov %.3f'%(n,T[n],c[3],c[0].real,c[0].imag,c[1],c[2]))
    for i in range(1,len(N)-1):
        a,b,c=N[i-1],N[i],N[i+1]
        if len(R[b])>1: continue
        p=R[a][0][0]+(R[c][0][0]-R[a][0][0])*(b-a)/(c-a); d=abs(R[b][0][0]-p)
        if d>.03*abs(R[b][0][0])+2e-4: print('   jump at',b,T[b],R[b][0][0],d)
        if R[b][0][2]<.9: print('   overlap',b,T[b],R[b][0][2])

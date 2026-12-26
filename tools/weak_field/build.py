"""Tables from the matched modes: weak_field_points.csv, weak_field_limits.csv, tab.tex"""
import csv
from fit import *
out=open('weak_field_points.csv','w'); out.write('# Matched modes: chi/(1-omega), convention exp(i(k phi - chi t)), Re chi sign as for scalar stars (flipped for Dirac k!=0)\nmatter,l,k,omega,re,im,source,used_in_fit\n')
lim=open('weak_field_limits.csv','w'); lim.write('# chi/(1-omega) = X0 + X1 (1-omega) + X2 (1-omega)^2\nl,k,newton_re,newton_im,matter,n_stars,min_1-omega,cut,X0_re,X0_im,X1_re,X1_im,abs_X0-newton,change_with_linear_fit\n')
T=open('tab.tex','w'); mx={}; R={}
c=lambda z,n:('%.*f'%(n,z.real) if abs(z.imag)<1e-3 else '%.*f%+.*fi'%(n,z.real,n,z.imag))
for l in range(6):
    for k in range(l+2):
        sel=[z for kk,p,z,s in SP[l] if kk==k and p==0]; G=[z for z in sel if z.imag>1e-3]
        if k==0: G=[min(z.real for z in sel if z.real>1e-3)+0j]
        for X in G:
            row=[]; cut=CUT.get((l,k),.052)
            for mat in ('scalar','dirac','proca'):
                o=follow(mat,l,k,X); r=fit(o,cut)
                for e,z,src in o: out.write('%s,%d,%d,%.8f,%.6f,%.6f,%s,%d\n'%(mat,l,k,1-e,z.real,z.imag,src,e<cut))
                if r is None: row+=['--','--']; print('no fit',l,k,mat,len(o)); continue
                a,b=r[0][0],r[0][1]; mx.setdefault(mat,[]).append((abs(a-X),l,k)); R[l,k,mat]=b
                lim.write('%d,%d,%.6f,%.6f,%s,%d,%.5f,%g,%.6f,%.6f,%.4f,%.4f,%.1e,%.1e\n'%(l,k,X.real,X.imag,mat,r[2],r[3],cut,a.real,a.imag,b.real,b.imag,abs(a-X),r[1]))
                row+=[c(a,4),c(b,2) if k else '%.2f'%b.real]
            T.write('%d & %d & $%s$ & $%s$ & $%s$ & $%s$ & $%s$ & $%s$ & $%s$\\\\\n'%(l,k,c(X,5),row[0],row[2],row[4],row[1],row[3],row[5]))
for m,v in mx.items(): print(m,len(v),'median %.1e'%np.median([x[0] for x in v]),'max',sorted(v)[-3:])
print('X1 Dirac minus mean of scalar and Proca, and Proca - scalar:')
for (l,k,m),b in sorted(R.items()):
    if m=='dirac' and (l,k,'proca') in R and (l,k,'scalar') in R: s,p=R[l,k,'scalar'],R[l,k,'proca']; print(l,k,np.round(b-(s+p)/2,3),np.round(p-s,3))

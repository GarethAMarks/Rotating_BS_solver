import sys,glob,re,os
gvmax=float(os.environ.get('GV','2e-2'))
for f in sorted(glob.glob('/home/user/sol/out/'+sys.argv[1]+'.txt')):
    L=open(f).read(); ev={}
    for m in re.finditer(r'chi ([+-][\d.]+) ([+-][\d.]+)i\s+gv ([\d.e+-]+)',L):
        a,b,g=map(float,m.groups())
        if b>5e-4 and g<gvmax:
            k=(round(a,5),round(b,5)); ev[k]=min(g,ev.get(k,9))
    print(os.path.basename(f)[:-4].ljust(16),'DONE' if 'DONE rc=0' in L else 'RUN ',' '.join('%+.5f%+.5fi(%.0e)'%(a,b,g) for (a,b),g in sorted(ev.items(),key=lambda x:-x[0][1])[:8]))

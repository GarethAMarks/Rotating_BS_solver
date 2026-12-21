import sys,glob,re,os
for f in sorted(glob.glob('/home/user/sol/out/'+(sys.argv[1] if len(sys.argv)>1 else '*')+'.txt')):
    L=open(f).read()
    ev=set()
    for m in re.finditer(r'chi ([+-][\d.]+) ([+-][\d.]+)i\s+gv ([\d.e+-]+)\s+lv ([\d.e+-]+)',L):
        re_,im,gv,lv=map(float,m.groups())
        if re_>=-1e-6: ev.add((round(re_,6),round(im,6),gv,lv))
    ev=sorted(ev,key=lambda e:e[2])[:4]
    print(os.path.basename(f)[:-4].ljust(14),'DONE' if 'DONE rc=0' in L else 'RUN/FAIL',' '.join('%.6f%+.6fi(gv%.0e,lv%.0e)'%e for e in ev))

import sys,re,glob
# usage: pick.py target pattern...  -> per file, eigenvalues within 'rad' of target (gv<gvmax)
t=complex(sys.argv[1]); rad=float(sys.argv[2])
for pat in sys.argv[3:]:
  for fn in sorted(glob.glob(pat)):
    c=[]
    for l in open(fn):
        m=re.match(r'\s+chi ([+-][\d.]+) ([+-][\d.]+)i\s+gv ([\d.e+-]+)',l)
        if m:
            z=complex(float(m[1]),float(m[2]))
            if abs(z-t)<rad and (z,float(m[3])) not in c: c.append((z,float(m[3])))
    c.sort(key=lambda x:abs(x[0]-t))
    print(fn.split('/')[-1][:-4].ljust(22),'  '.join('%+.6f%+.6fi(gv%.0e)'%(z.real,z.imag,g) for z,g in c[:4]))

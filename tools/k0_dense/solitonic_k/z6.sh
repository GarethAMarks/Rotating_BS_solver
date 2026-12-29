# z6.sh M K WTOP WMIN [LMAX] : distant boundary, LMAX 46; starts at the traced star nearest WTOP -> modes/s<M>k<K>_dn6.csv
read C F < <(python3 - $1 $2 $3 $4 <<'P'
import csv,glob,json,sys
m,k,w1,w0=sys.argv[1:]
R=[r for z in '45' for f in glob.glob(f'modes/s{m}k{k}_dn{z}.csv') for r in csv.DictReader(open(f))]
r=min(R,key=lambda r:abs(float(r['omega'])-float(w1)))
S=sorted({(w,f) for L in json.load(open(f'sol/s{m}.json')).values() for w,f in L if float(w0)<w<float(r['omega'])-.004 and 'past' not in f},reverse=True)
print('%s%+.7fj'%(r['chi_re'],float(r['chi_im'])),'sol/'+r['background'],*[f for _,f in S[::3]])
P
)
L=${5:-46}
K=$2 NS=110 NTH=$((L/2+4)) LMAX=$L RMAX=150 BSTR=1 RLIN=30 RPOW=4 NK=12 NK0=25 OUTDIR=modes OMP_NUM_THREADS=4 MKL_NUM_THREADS=4 /home/user/w/v/bin/python /home/user/rotating_bs_solver/tools/k0_dense/trackR.py s$1k$2_dn6 $C $F > modes/s$1k$2_dn6.log 2>&1

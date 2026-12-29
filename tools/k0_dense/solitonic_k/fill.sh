# fill.sh M K : every star in .64-.76 (sharp minimum or end of the rate)
echo 500 > /proc/self/oom_score_adj
read C F < <(python3 - $1 $2 <<'P'
import csv,glob,json,sys
m,k=sys.argv[1:]
R=[r for z in '34' for f in glob.glob(f'modes/s{m}k{k}_dn{z}.csv') for r in csv.DictReader(open(f))]
r=min(R,key=lambda r:abs(float(r['omega'])-.757))
S=sorted({(w,f) for L in json.load(open(f'sol/s{m}.json')).values() for w,f in L if .64<w<float(r['omega'])-1e-4 and 'past' not in f},reverse=True)
print('%s%+.7fj'%(r['chi_re'],float(r['chi_im'])),'sol/'+r['background'],*[f for _,f in S])
P
)
K=$2 NS=100 NTH=21 LMAX=34 RMAX=60 BSTR=3 NK=14 NK0=30 OUTDIR=modes OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 /home/user/w/v/bin/python /home/user/rotating_bs_solver/tools/k0_dense/trackR.py s$1k$2_fill4 $C $F > modes/s$1k$2_fill4.log 2>&1

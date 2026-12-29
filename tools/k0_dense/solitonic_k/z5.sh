# z5.sh M K WMIN : distant-boundary zone (omega < .58) with LMAX 34 or m+k+28, from the last star of zone 4, every third star
L=$(( $1+$2+30 )); [ $L -lt 34 ] && L=34
[ -s modes/s$1k$2_dn5.csv ] && { mkdir -p old24; mv modes/s$1k$2_dn5.* old24/; }
read C F < <(python3 - $1 $2 $3 <<'P'
import csv,json,sys
m,k,w0=sys.argv[1:]
r=list(csv.DictReader(open(f'modes/s{m}k{k}_dn4.csv')))[-1]
S=sorted({(w,f) for L in json.load(open(f'sol/s{m}.json')).values() for w,f in L if float(w0)<w<float(r['omega'])-.004 and 'past' not in f},reverse=True)
print('%s%+.7fj'%(r['chi_re'],float(r['chi_im'])),'sol/'+r['background'],*[f for _,f in S[::3]])
P
)
exec 9>/tmp/st_heavy; flock 9; K=$2 NS=130 NTH=$((L/2+4)) LMAX=$L RMAX=150 BSTR=1 RLIN=30 RPOW=4 NK=16 NK0=40 OUTDIR=modes OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 /home/user/w/v/bin/python /home/user/rotating_bs_solver/tools/k0_dense/trackR.py s$1k$2_dn5 $C $F > modes/s$1k$2_dn5.log 2>&1

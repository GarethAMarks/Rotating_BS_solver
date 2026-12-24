"""Compact end of an m = 2, k = 2 branch on a grid with a finer centre (run in the work directory of kbranch.py).
usage: m2end.py TABLE.csv BRANCH R b Ns LMAX OMEGA_TOP TAG [CHI_RE CHI_IM]
Stars and the start value (unless given) come from TABLE (assemble_k.py). Used: 50 4.8 150 24-32 from omega .56 (legs f, f1, f2)
and 35 5.5 160 24 from .53 (leg g)."""
import csv, os, subprocess, sys
table, branch, R, b, Ns, L, top, tag = sys.argv[1:9]
t = [r for r in csv.DictReader(open(table)) if (r['m'], r['k'], r['branch']) == ('2', '2', branch) and float(r['omega']) < float(top)]
t.sort(key=lambda r: float(r['phi_max']))
c = sys.argv[9:11] or (t[0]['chi_re'], t[0]['chi_im'])
e = dict(os.environ, OUTDIR='modes', NS=Ns, NTH=str(int(L) // 2 + 4), LMAX=L, RMAX=R, BSTR=b, NK='16', NK0='40', OMP_NUM_THREADS='1', MKL_NUM_THREADS='1')
subprocess.call([sys.executable, os.path.join(os.path.dirname(os.path.abspath(__file__)), 'followL.py'), tag, '2',
                 str(complex(float(c[0]), float(c[1]))).strip('()')] + ['seg/' + r['profile'] for r in t],
                env=e, stdout=open('modes/%s.log' % tag, 'w'), stderr=subprocess.STDOUT)

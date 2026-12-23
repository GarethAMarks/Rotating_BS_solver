"""Every converged mode (res < 2e-3) of the candidate stars with Im chi > 1e-5, with no cut on gauge violation; and how well each sector's band is covered."""
import re,collections
C=['q1_L1000','q2_L1000','q2_L1500','q2_L2000','q3_L3000','q4_L4000','q5_L10000','q6_L10000']; n=collections.Counter(); bad=collections.Counter()
P=re.compile(r'(\S+) k(\d)([eo]) (Ns\d+ Nth\d+) \S+ \S+ chi (\S+) (\S+)i res (\S+) matter (\S+) gv (\S+)')
for l in sorted(set(open('out/survey_all.txt'))):
    m=P.match(l)
    if not m or m[1][:-6].rstrip('_') not in C: continue
    re_,im,res=float(m[5]),float(m[6]),float(m[7])
    if -.045<re_<.02 and abs(im)<5e-3: n[m[1],m[2]+m[3]]+=1; bad[m[1],m[2]+m[3]]+=res>2e-3
    if res<2e-3 and im>1e-5: print(l.strip())
for k in sorted(n): print(k,n[k],'unconverged',bad[k])

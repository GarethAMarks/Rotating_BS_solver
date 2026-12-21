import re,os
rows=[l.split() for l in open('jobs.txt')]
def near(fn,t):
    if not os.path.exists(fn): return None
    best=None
    for l in open(fn):
        m=re.match(r'\s*chi ([-+][\d.]+) ([-+][\d.]+)i\s+gv (\S+)',l)
        if m:
            c=complex(float(m[1]),float(m[2]))
            if best is None or abs(c-t)<abs(best[0]-t): best=(c,float(m[3]))
    return best
print('star w k eq stored | B(ord6 b3) | C(ord6 b4) | D(B+gsrc.05 damp.5) | max|dev|')
for f,w,k,eq,t in rows:
    t=complex(t); out=[]; ref=None
    for c in 'BCD':
        b=near(f'out/{c}_{f}_w{w}_k{k}_eq{eq}.txt',t)
        out.append(b)
    s=' | '.join(f'{b[0].real:+.6f}{b[0].imag:+.6f}i' if b else 'pending' for b in out)
    vals=[b[0] for b in out if b]
    dev=max(abs(v-vals[0]) for v in vals) if vals else float('nan')
    print(f,w,k,eq,f'{t:.6f}','|',s,'|',f'{dev:.1e}')

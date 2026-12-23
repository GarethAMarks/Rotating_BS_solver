"""sched.py : run every sector listed by missing.py, at most 4 at once and within a memory budget; a sector that is killed is retried"""
import subprocess,time,collections
BUD=12.5; order={'L':-2,'M':-1,'2':0,'3':1,'S':2,'R':2,'G':3,'1':4}
est=lambda s,k,g: 3.0 if g=='L' else 3.8 if g=='M' else {'3':3.7,'S':3.7,'R':3.2,'2':2.9,'G':2.9,'1':2.2}[g] if s>=5 else {'3':3.0,'S':3.0,'R':2.6,'2':2.2,'G':2.2,'1':1.7}[g] if s==4 else {'3':2.4,'S':2.6,'R':2.2}.get(g,1.7)
tries=collections.Counter(); run={}
while True:
    todo=[(int(a),int(b),c) for a,b,c in (l.split() for l in subprocess.run(['/tmp/pv/bin/python','missing.py'],capture_output=True,text=True).stdout.splitlines())]
    todo=sorted((t for t in todo if tries[t]<3 and t not in run),key=lambda t:(order[t[2]],-t[0] if t[2]!='1' else t[0]))
    if not todo and not run: break
    for t in todo:
        if len(run)>=4: break
        if sum(est(*r) for r in run)+est(*t)>BUD: continue
        tries[t]+=1; run[t]=subprocess.Popen(['./jobp.sh',str(t[0]),str(t[1]),t[2]]); time.sleep(6)
    n=len(run)
    while len(run)==n and n: 
        time.sleep(1); [run.pop(t) for t in list(run) if run[t].poll() is not None]
open('cp/ALL','w').write('done\n')

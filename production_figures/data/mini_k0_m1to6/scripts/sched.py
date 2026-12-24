"""run lane.py jobs from queue.txt: fields m start stop c0 R tag Ns Nth b mem_GB thin ; waits for memory, cores and backgrounds"""
import subprocess,time,os
run={}; done=set()
def avail(): return int([l for l in open('/proc/meminfo') if 'MemAvailable' in l][0].split()[1])/1e6
bgl=lambda: open('bg.log').read()+(open('bg2.log').read() if os.path.exists('bg2.log') else '')
while True:
    for t in [t for t,(p,_) in run.items() if p.poll() is not None]: print(time.strftime('%T'),t,'exit',run[t][0].returncode,flush=True); (done.discard(t) if run[t][0].returncode not in (0,1) else None); del run[t]
    J=[l.split() for l in open('queue.txt') if l.strip() and l[0]!='#']
    todo=[j for j in J if j[5] not in done]
    if not todo and not run and os.path.exists('STOP'): break
    b=bgl()
    for j in todo:
        need=j[11].split(',')
        if len(run)>=int(open('ncpu').read()) or not all(n+' ' in b for n in need): continue
        used=sum(x for _,x in run.values())
        if used+float(j[9])>14 or avail()<float(j[9])+2: continue
        p=subprocess.Popen(['v/bin/python','lane.py']+j[:9]+[j[12]],env=dict(os.environ,THIN=j[10],OMP_NUM_THREADS='1',MKL_NUM_THREADS='1'))
        run[j[5]]=(p,float(j[9])); done.add(j[5]); print(time.strftime('%T'),'start',j[5],flush=True); time.sleep(3); break
    time.sleep(3)

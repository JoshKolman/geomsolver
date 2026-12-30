# timing.py OLD NEW OUT [quick] : the two runners in turn, no time limit; then each sampled
import os,subprocess,sys,time,json
old,new,out=sys.argv[1:4]; quick=len(sys.argv)>4
os.makedirs(out,exist_ok=True); here=os.path.dirname(os.path.abspath(__file__))
rows=[]
def run(name,b,case,env={},cores=None,tag=''):
    e=dict(os.environ,**env); t=time.time()
    p=subprocess.Popen([b,case,out+'/a.stl',out+'/a.step'],env=e,stdout=subprocess.PIPE,stderr=subprocess.DEVNULL,
        preexec_fn=(lambda: os.sched_setaffinity(0,cores)) if cores else None)
    said=p.stdout.read().decode().strip(); _,st,r=os.wait4(p.pid,0); p.returncode=st; w=time.time()-t
    try: own=json.loads(said.splitlines()[-1])['seconds']
    except Exception: own=None
    row=dict(kernel=name,case=case,tag=tag,own=own,wall=w,user=r.ru_utime,sys=r.ru_stime,mb=r.ru_maxrss/1024,
        minflt=r.ru_minflt,majflt=r.ru_majflt,vol=r.ru_nvcsw,inv=r.ru_nivcsw,status=st)
    rows.append(row)
    print('%-7s %-46s %-9s own %7.2f wall %7.2f user %7.1f sys %6.1f %6.0f MB faults %9d switches %8d/%7d rc %d'%(
        name,case,tag,own or -1,w,r.ru_utime,r.ru_stime,row['mb'],r.ru_minflt,r.ru_nvcsw,r.ru_nivcsw,st),flush=True)
    json.dump(rows,open(out+'/rows.json','w'))
    for f in('a.stl','a.step'):
        if os.path.exists(out+'/'+f): os.remove(out+'/'+f)
K=[('0.45.1',old),('branch',new)]
B,T='integration/benchy','swept/tumbling-benchy'
OTHERS=['swept/spiroid-face-gear-hobbed-by-its-worm','swept/tumbling-torus-crossed-union','parts/knurled-cap-threaded-inside','cnc/ball-end-surface-raster']
if quick: B,T,OTHERS='swept/tumbling-cube','swept/tumbling-torus',['swept/tumbling-torus-thin']
for k in (K,K[::-1],K):
    for n,b in k: run(n,b,T)
for c in [B,B]+OTHERS:
    for n,b in K: run(n,b,c)

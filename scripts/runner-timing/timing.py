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
K=[('0.44.0',old),('0.45.1',new)]
B,T='integration/benchy','swept/tumbling-benchy'
OTHERS=['swept/spiroid-face-gear-hobbed-by-its-worm','swept/tumbling-torus-crossed-union','parts/knurled-cap-threaded-inside','cnc/ball-end-surface-raster']
if quick: B,T,OTHERS='swept/tumbling-cube','swept/tumbling-torus',['swept/tumbling-torus-thin']
MEM=dict(MALLOC_TOP_PAD_='67108864',MALLOC_TRIM_THRESHOLD_='4294967296',MALLOC_MMAP_THRESHOLD_='1073741824')
for i in range(2):
    for n,b in K: run(n,b,B)
for n,b in K[::-1]: run(n,b,T)
for c in OTHERS:
    for n,b in K: run(n,b,c)
for n,b in K: run(n,b,B,MEM,None,'memory')
for n,b in K: run(n,b,B,{},{0},'1 core')
for n,b in K: run(n,b,B,{},{0,1},'cores 0,1')
for n,b in K: run(n,b,B,{},{0,2},'cores 0,2')
for n,b in K[::-1]: run(n,b,T,{},None,'again')
run(*K[1],T,MEM,None,'memory')
for c,us in((B,10000),(OTHERS[0],10000),(T,20000)):
    for n,b in K: run(n,b,c,dict(SAMP_OUT='%s/%s-%s.smp'%(out,c.split('/')[1],n),SAMP_US=str(us),LD_PRELOAD=here+'/samp.so'),None,'sampled')

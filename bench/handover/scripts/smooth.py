# smooth.py <tag> <file of id-op lines>: the edit at 1, 1/2, 1/4, 1/50 of its size: dV over size must run smoothly to the limit
import subprocess,sys,os
from concurrent.futures import ThreadPoolExecutor
S='/tmp/kl'; os.chdir('/opt/kernel-lab/bench')
tag=sys.argv[1]
def vol(prog,o):
    try: p=subprocess.run([f'{S}/bzk-run-{tag}','../corpus',o],input=prog,capture_output=True,text=True,timeout=15)
    except subprocess.TimeoutExpired: return None
    l=(p.stdout.strip().split('\n') or [''])[-1]
    if not l.startswith('ok'): return None
    try: return float(subprocess.run(['tools/tightvol',o],capture_output=True,text=True,timeout=30).stdout.split()[0])
    except Exception: return None
def one(c):
    ls=open(f'{S}/user/in4/u{c}.in').read().strip().split('\n'); o=f'/dev/shm/sm-{c}.brep'
    w=ls[-1].split(); v0=vol('1 1e12 0 1\n'+ls[1]+'\n',o); r=[]
    for k in (1,.5,.25,.02):
        q=list(w); q[2]=repr(float(w[2])*k)
        v=vol('\n'.join(ls[:-1]+[' '.join(q)])+'\n',o)
        r.append('refused' if v is None or v0 is None else f'{(v-v0)/k:.6g}')
    if os.path.exists(o): os.remove(o)
    return c,w[0],w[2][:8],'V',f'{v0:.6g}' if v0 else v0,'|',*r
with ThreadPoolExecutor(3) as e:
    for r in e.map(one,[l.strip() for l in open(sys.argv[2]) if l.strip()]): print(*r,flush=True)

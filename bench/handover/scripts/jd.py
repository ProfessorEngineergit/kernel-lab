# jd.py <tag> <pattern> [log]: refused edits that OCCT solves: ours now, and what OCCT did to the volume
import subprocess,sys,re,os
from concurrent.futures import ThreadPoolExecutor
S='/tmp/kl'; os.chdir('/opt/kernel-lab/bench')
tag,pat=sys.argv[1:3]; log=sys.argv[3] if len(sys.argv)>3 else 'f-k70-1.txt'
def run(r,prog,o,t=20):
    try: p=subprocess.run([r,'../corpus',o],input=prog,capture_output=True,text=True,timeout=t)
    except subprocess.TimeoutExpired: return 'timeout'
    l=(p.stdout.strip().split('\n') or [''])[-1]
    if not l.startswith('ok'): return (l or 'crash')[:70]
    try: v=float(subprocess.run(['tools/tightvol',o],capture_output=True,text=True,timeout=30).stdout.split()[0])
    except Exception: v=float('nan')
    ok='valid 1' in subprocess.run(['tools/brepcheck',o],capture_output=True,text=True).stdout.split('\n')[0]
    return v,ok
def one(x):
    i,k=x; f=f'{S}/user/in4/u{i}-{k}.in'
    if not os.path.exists(f): return i,k,'no program'
    p=open(f).read(); ls=p.strip().split('\n'); o=f'/dev/shm/jd-{i}-{k}.brep'
    base='1 1e12 0 1\n'+ls[1]+'\n'
    a=run(S+'/bzk-run-'+tag,p,o); b=run('occt-native/runner',p,o); v0=run('occt-native/runner',base,o)
    if os.path.exists(o): os.remove(o)
    d=lambda r: r if isinstance(r,str) else f'{r[0]-v0[0]:+.5g}{"" if r[1] else " INVALID"}' if not isinstance(v0,str) else str(r)
    return i,k,'ours',d(a),'| occt',d(b),'| v0',v0 if isinstance(v0,str) else f'{v0[0]:.6g}', '|',ls[-1][:70]
c=[]
for l in open(f'{S}/user/{log}'):
    p=l.rstrip('\n').split('|')
    if len(p)>3 and re.search(pat,p[1]) and not p[2].startswith('ok') and p[3].startswith('ok'): c.append((p[0],p[1]))
with ThreadPoolExecutor(3) as e:
    for r in e.map(one,c): print(*r,flush=True)

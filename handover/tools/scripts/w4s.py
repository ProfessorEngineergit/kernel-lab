#!/usr/bin/env python3
# w4.py <runner> <id> <path>: rounds, bevels, hollows, moved, tilted and removed faces of an imported model, beside OCCT's answer.
# Refused, invalid or different ones go to user/in4/.
import subprocess,sys,re,os,random,math
S='/tmp/kl'; B='/opt/kernel-lab/bench/'; T=B+'tools/'; C='/opt/kernel-lab/corpus'
R,i,p=sys.argv[1:4]; t=f'/dev/shm/wu{os.getpid()}.brep'; rnd=random.Random(int(i)+int(os.environ.get('SEED','0')))
def tool(x,to=20):
    try: return subprocess.run([T+x,t],capture_output=True,text=True,timeout=to).stdout
    except subprocess.TimeoutExpired: return ''
def run(r,prog):
    try: os.remove(t)
    except OSError: pass
    try: o=(subprocess.run([r,C,t],input=prog,capture_output=True,text=True,timeout=15,env={**os.environ,'BZK_APP':'1'}).stdout.strip().split('\n') or [''])[-1]
    except subprocess.TimeoutExpired: return 'timeout',None,''
    if not o.startswith('ok'): return (o or 'crash')[:140],None,''
    if not os.path.exists(t) or os.path.getsize(t)<10: return 'empty',0.0,''
    if not any(l.strip()=='So' for l in open(t)): return 'empty',0.0,o.split()[1]
    ok=tool('brepcheck').split('\n')[0]
    try: v=float(tool('tightvol').split()[0])
    except Exception: v=None
    return ('ok' if 'valid 1' in ok else 'INVALID'),v,o.split()[1]
imp=f'import {p}\n'
st,v0,ms=run(R,'1 1e12 0 1\n'+imp)
if st!='ok' or not v0 or v0!=v0: sys.exit()
L=open(t).read().split('\n')
if sum(l.strip()=='So' for l in L)!=1: sys.exit()
try: r=[float(x) for x in tool('refspread').split() if re.fullmatch(r'-?[\d.]+(e[+-]?\d+)?',x)]; op=r[2]-r[1]
except Exception: sys.exit()
vs=[[float(x) for x in L[k+2].split()] for k,l in enumerate(L) if l.strip()=='Ve']; vs=[v for v in vs if len(v)==3]
if len(vs)<3: sys.exit()
dot=lambda a,b:sum(x*y for x,y in zip(a,b)); sub=lambda a,b:[x-y for x,y in zip(a,b)]; mad=lambda a,d,s:[x+s*y for x,y in zip(a,d)]
cross=lambda a,b:[a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]]
def unit(a): l=math.sqrt(dot(a,a)); return [x/l for x in a]
diag=math.dist([min(v[k] for v in vs) for k in range(3)],[max(v[k] for v in vs) for k in range(3)])
F=[]
for l in tool('picks',25).split('\n'):
    w=l.split()
    if w and w[0]=='F' and w[8]=='0' and float(w[7])>1e-3*diag*diag: F.append(([float(x) for x in w[1:4]],[float(x) for x in w[4:7]],float(w[7])))
if not F or len(L)>60000: sys.exit()
P=[l.split() for l in tool('picks',25).split('\n') if l]
n3=lambda v:' '.join(repr(float(x)) for x in v)

E=[w for w in P if w[0]=='E' and abs(float(w[6]))>5 and float(w[4])>2e-3*diag]; CY=[w for w in P if w[0]=='F' and w[8]=='1']; O=[w for w in P if w[0]=='F' and w[8]!='0']
at=lambda w:' '.join(w[1:4]); ops=[]
for name,n in (('fillet',1),('fillet',1),('chamfer',1),('fillet',3)):
    if len(E)>=n:
        es=rnd.sample(E,n); r=diag*rnd.choice([.002,.005,.015]); ops.append((name if n==1 else name+'s',f'{name} 0 {r!r} {n} '+' '.join(map(at,es))))
big=max(F,key=lambda f:f[2]); f=rnd.choice(F)
ops.append(('shell',f'shell 0 {diag*rnd.choice([.003,.01])!r} 1 {n3(big[0])}'))
ops.append(('push',f'offsetFaces 0 {diag*rnd.choice([-.03,-.01,.01,.03])!r} 1 {n3(f[0])}'))
if CY: ops.append(('bore',f'offsetFaces 0 {diag*rnd.choice([-.003,.003,.01])!r} 1 {at(rnd.choice(CY))}'))
if O: ops.append(('remove',f'removeFaces 0 1 {at(rnd.choice(O))}'))
side=[(a,b) for a in F for b in F[:12] if abs(dot(a[1],b[1]))<1e-6]
if side: a,b=rnd.choice(side); ops.append(('draft',f'draft 0 {math.radians(rnd.choice([1,3]))!r} {n3(b[1])} {n3(b[0])} 1 {n3(a[0])}'))
os.makedirs(S+'/user/in4',exist_ok=True)
if os.environ.get('ONLY'):
    os.makedirs(S+'/user/insh',exist_ok=True)
    for k,(name,st_) in enumerate(ops):
        if name==os.environ['ONLY']: open(f'{S}/user/insh/u{i}-{k}{name}.in','w').write('1 1e12 1 2\n'+imp+st_+'\n')
    sys.exit()
for k,(name,st_) in enumerate(ops):
    pr='1 1e12 1 2\n'+imp+st_+'\n'; a=run(R,pr); c=run(B+'occt-native/runner',pr)
    say=''
    if a[1] is not None and c[1] is not None: say='same' if abs(a[1]-c[1])<=max(2e-6*abs(v0),2*op) else f'DIFF {a[1]-v0:.6g} {c[1]-v0:.6g}'
    if a[0]!='ok' or say!='same': open(f'{S}/user/in4/u{i}-{k}{name}.in','w').write(pr)
    print(f'{i}|{k}{name}|{a[0]}|{c[0]}|{say}|{a[2]}|{c[2]}',flush=True)
try: os.remove(t)
except OSError: pass

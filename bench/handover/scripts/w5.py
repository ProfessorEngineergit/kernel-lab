#!/usr/bin/env python3
# w5.py <runner> <id> <path>: pockets, bosses, splits and rows of two or three edits on an imported model, beside OCCT's answer.
# Refused, invalid or different ones go to user/in5/.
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
at=lambda w:' '.join(w[1:4]); seqs=[]
big=max(F,key=lambda f:f[2]); f=rnd.choice(F); g=rnd.choice(F)
rad=lambda:diag*rnd.choice([.01,.03,.08])
def tool_at(f,deep,r):
    # a round tool on the face f: from outside into the solid by `deep` (cut), or from inside out (fuse)
    p,n=f[0],f[1]; o=mad(p,n,-deep); return f'cylinder {n3(o)} {n3(n)} {r!r} {deep*1.0+diag*.1!r}'
def boss(f,h,r): return f'cylinder {n3(mad(f[0],f[1],-diag*.002))} {n3(f[1])} {r!r} {h!r}'
seqs.append(('pocket',[tool_at(f,diag*rnd.choice([.01,.05]),rad()),'cut 0 1']))
seqs.append(('boss',[boss(f,diag*rnd.choice([.02,.1]),rad()),'fuse 0 1']))
seqs.append(('flushboss',[f'cylinder {n3(f[0])} {n3(f[1])} {rad()!r} {diag*.05!r}','fuse 0 1']))
u=unit([rnd.gauss(0,1) for _ in range(3)]); mid=[sum(v[k] for v in vs)/len(vs) for k in range(3)]
seqs.append(('split',[f'split 0 {n3(mid)} {n3(u)}'])); seqs.append(('splitlevel',[f'split 0 {n3(mid)} {n3(g[1])}']))
def edit(k):
    c=rnd.choice(['fillet','fillet','chamfer','shell','push','bore','draft'])
    if c in('fillet','chamfer') and E:
        n=rnd.choice([1,2]); es=rnd.sample(E,min(n,len(E))); return c,f'{c} {k} {diag*rnd.choice([.002,.005])!r} {len(es)} '+' '.join(map(at,es))
    if c=='bore' and CY: return c,f'offsetFaces {k} {diag*rnd.choice([-.002,.002])!r} 1 {at(rnd.choice(CY))}'
    if c=='shell': return c,f'shell {k} {diag*rnd.choice([.003,.008])!r} 1 {n3(big[0])}'
    if c=='draft':
        side=[(a,b) for a in F for b in F[:12] if abs(dot(a[1],b[1]))<1e-6]
        if side: a,b=rnd.choice(side); return c,f'draft {k} {math.radians(1)!r} {n3(b[1])} {n3(b[0])} 1 {n3(a[0])}'
    h=rnd.choice(F); return 'push',f'offsetFaces {k} {diag*rnd.choice([-.01,.01,.02])!r} 1 {n3(h[0])}'
for q in range(4):
    n=rnd.choice([2,3]); s=[]; nm=[]
    for k in range(n): a,b=edit(k); nm.append(a); s.append(b)
    seqs.append(('row'+str(n)+'-'+'-'.join(nm),s))
os.makedirs(S+'/user/in5',exist_ok=True)
for k,(name,st_) in enumerate(seqs):
    pr=f'1 1e12 {len(st_)} {len(st_)+1}\n'+imp+'\n'.join(st_)+'\n'; a=run(R,pr); c=run(B+'occt-native/runner',pr)
    say=''
    if a[1] is not None and c[1] is not None: say='same' if abs(a[1]-c[1])<=max(2e-6*abs(v0),2*op) else f'DIFF {a[1]-v0:.6g} {c[1]-v0:.6g}'
    if a[0]!='ok' or say!='same': open(f'{S}/user/in5/u{i}-{k}{name.split("-")[0]}.in','w').write(pr)
    print(f'{i}|{k}{name}|{a[0]}|{c[0]}|{say}|{a[2]}|{c[2]}',flush=True)
try: os.remove(t)
except OSError: pass

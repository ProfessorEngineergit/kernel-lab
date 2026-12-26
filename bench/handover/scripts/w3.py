#!/usr/bin/env python3
# w3.py <runner> <id> <path>: what a user does to an imported model, checked by volume balance: holes, bosses, pockets and pads on
# its flat faces, flush with its corners and walls, its mirror image. Refused or wrong ones go to user/in/, with OCCT's answer.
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
n3=lambda v:' '.join(repr(float(x)) for x in v)
def box(o,x,y,z,a,b,h):   # from the corner o along x and y, height h along z
    q=[(0,0),(a,0),(a,b),(0,b)]; segs=' '.join(f'l {q[k][0]!r} {q[k][1]!r} {q[(k+1)%4][0]!r} {q[(k+1)%4][1]!r}' for k in range(4))
    return f'extrude P {n3(o)} {n3(z)} {n3(x)} 1 4 {segs} {h!r} 0\n',abs(a*b*h)
ops=[]
f=rnd.choice(F); s=math.sqrt(f[2]); r=s*rnd.choice([.05,.15,.3])
ops.append(('hole','cut',f'cylinder {n3(f[0])} {n3([-x for x in f[1]])} {r!r} {2*diag!r}\n',math.pi*r*r*2*diag))
f=rnd.choice(F); s=math.sqrt(f[2]); r=s*rnd.choice([.05,.15,.3]); h=diag*rnd.choice([.02,.05,.1])
ops.append(('blind','cut',f'cylinder {n3(f[0])} {n3([-x for x in f[1]])} {r!r} {h!r}\n',math.pi*r*r*h))
f=rnd.choice(F); s=math.sqrt(f[2]); r=s*rnd.choice([.05,.2,.6]); h=diag*rnd.choice([.05,.2])
ops.append(('boss','fuse',f'cylinder {n3(f[0])} {n3(f[1])} {r!r} {h!r}\n',math.pi*r*r*h))
for name,sgn in (('pad',1),('pocket',-1),('pad',1),('pocket',-1)):
    f=rnd.choice(F); on=[v for v in vs if abs(dot(sub(v,f[0]),f[1]))<1e-6]
    if len(on)<2: continue
    a=rnd.choice(on); far=[v for v in on if math.dist(v,a)>.02*diag]
    if not far: continue
    b=min(far,key=lambda v:math.dist(v,a)) if rnd.random()<.7 else rnd.choice(far)
    x=unit(sub(b,a)); y=cross(f[1],x)
    if dot(sub(f[0],a),y)<0: y=[-c for c in y]
    w=math.dist(a,b)*rnd.choice([1,1,.5]); d=math.sqrt(f[2])*rnd.choice([.2,.5,1]); h=diag*rnd.choice([.03,.1])
    z=[sgn*c for c in f[1]]; o=a
    if dot(cross(x,y),z)<0: o=mad(a,x,w); x=[-c for c in x]
    st_,v_=box(o,x,y,z,w,d,h); ops.append((name,'fuse' if sgn>0 else 'cut',st_,v_))
f=max(F,key=lambda f:min(-dot(sub(v,f[0]),f[1]) for v in vs)); ops.append(('mirror','fuse',f'import {p}\nmirror 1 {n3(f[0])} {n3(f[1])}\n',v0))
for k,(name,kind,tl,vt) in enumerate(ops):
    m=tl.count('\n'); pr=lambda q:f'1 1e12 {m+1} {m+2}\n{imp}{tl}{q} 0 {m}\n'
    a=run(R,pr(kind)); c=run(R,pr('intersect'))
    tol=max(2e-6*abs(v0),2*op,1e-9*diag**3)
    good=None if a[1] is None or c[1] is None else abs(a[1]+c[1]-v0-(vt if kind=='fuse' else 0))<=tol
    say='' if good is None else 'balance' if good else f'WRONG {a[1]:.9g}+{c[1]:.9g} of {v0:.9g}, {vt:.9g}'
    o=''
    if not (a[0] in('ok','empty') and c[0] in('ok','empty') and good):
        for q,x in ((kind,a),('intersect',c)):
            if x[0] in('ok','empty') and good is not False: continue
            open(f'{S}/user/in/u{i}-{k}{name}-{q}.in','w').write(pr(q)); y=run(B+'occt-native/runner',pr(q)); o+=f' {q}: occt {y[0][:30]} {y[1]}'
    print(f'{i}|{k}{name}|{a[0]}|{c[0]}|{say}|{a[2]}|{c[2]}|{o}',flush=True)
try: os.remove(t)
except OSError: pass

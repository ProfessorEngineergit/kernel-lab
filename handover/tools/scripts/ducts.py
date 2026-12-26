# ducts.py <tag>: lofts from n-gons/rectangles to circles (four arcs or a circle), opened at the round end, the flat end, both
import sys,math,subprocess,os
S='/tmp/kl'; tag=sys.argv[1]; os.chdir('/opt/kernel-lab/bench')
def poly(n,r,sx=1,sy=1):
    p=[(r*sx*math.cos(2*math.pi*(k-.5)/n-math.pi/2),r*sy*math.sin(2*math.pi*(k-.5)/n-math.pi/2)) for k in range(n)]
    return [('l',)+p[k]+p[(k+1)%n] for k in range(n)]
def arcs(n,r):
    a=lambda k:2*math.pi*(k-.5)/n-math.pi/2
    P=lambda t:(r*math.cos(t),r*math.sin(t))
    return [('a',)+P(a(k))+P(a(k+.5))+P(a(k+1)) for k in range(n)]
def prof(segs,z): return f"P 0 0 {z!r} 0 0 1 1 0 0 1 {len(segs)} "+' '.join(' '.join(x if isinstance(x,str) else repr(x) for x in s) for s in segs)
def run(b,st,o):
    try: r=subprocess.run([b,'../corpus',o],input=st,capture_output=True,text=True,timeout=30,env={**os.environ,'BZK_APP':'1'}).stdout.strip().split('\n')[-1]
    except subprocess.TimeoutExpired: r='timeout'
    return r
def vol(o): return subprocess.run(['tools/edgevol',o],capture_output=True,text=True).stdout.split(' ')[0]
def ok(o): return subprocess.run(['tools/brepcheck',o],capture_output=True,text=True).stdout.split('\n')[0]
B={'sq':(poly(4,14.142135623730951),arcs(4,5.656854249492381)),'sqbig':(poly(4,10),arcs(4,12)),'rect':(poly(4,14,1.5,.8),arcs(4,6)),'hex':(poly(6,10),arcs(6,5)),'tri':(poly(3,12),arcs(3,4)),'oct':(poly(8,10),arcs(8,7)),'sqc':(poly(4,14.142135623730951),[('c',0.,0.,5.656854249492381)])}
for n,(p,q) in B.items():
    for h in (20.,6.):
        for t in (.5,1.,2.):
            for o,pt in (('round','1 0 0 %r'%h),('flat','1 0 0 0'),('both','2 0 0 %r 0 0 0'%h)):
                st=f"1 1e12 1 2\nloft 1 2 {prof(p,0.)} {prof(q,h)}\nshell 0 {t} {pt}\n"
                a,b='/dev/shm/du.a','/dev/shm/du.b'
                for x in (a,b):
                    if os.path.exists(x): os.remove(x)
                r=run(f'{S}/bzk-run-{tag}',st,a); s=run('occt-native/runner',st,b)
                v=vol(a) if r.startswith('ok') else ''; w=vol(b) if s.startswith('ok') else ''
                print(n,h,t,o,'|',r[:70] if not v else r[:10],v[:14],ok(a) if v else '','|',s[:22],w[:14],ok(b) if w else '',flush=True)

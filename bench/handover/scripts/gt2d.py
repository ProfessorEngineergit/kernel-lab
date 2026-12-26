# expected volume of a box with a letter cut through, hollowed from below (flat walls square: a plane problem)
import sys,re,glob,os,pyclipper as pc
S='/tmp/kl/'
SC=1e8
def loops(l):
    n=int(l[11]);k=12;out=[]
    for _ in range(n):
        m=int(l[k]);k+=1;P=[]
        for _ in range(m):
            if l[k]=='l': P.append((float(l[k+1]),float(l[k+2])));k+=5
            else:
                c=list(map(float,l[k+2:k+10]));k+=10
                for i in range(400):
                    t=i/400;b=((1-t)**3,3*t*(1-t)**2,3*t*t*(1-t),t**3)
                    P.append((sum(b[j]*c[2*j] for j in range(4)),sum(b[j]*c[2*j+1] for j in range(4))))
        out.append([(int(x*SC),int(y*SC)) for x,y in P])
    return out
A=lambda ps:sum(pc.Area(p) for p in ps)/SC/SC
res=dict(re.findall(r'^(\S+) \| ok .*valid 1 (\S+)',open(S+sys.argv[1]).read(),re.M))
for n,v in sorted(res.items()):
    L=open(S+'gt/'+n+'.in').read().split('\n')
    b=list(map(float,L[1].split()[1:7]));shapes=[sorted(loops(x.split()),key=lambda p:-abs(pc.Area(p))) for x in L if x.startswith('extrude')]
    X0,Y0,_,X1,Y1,H=b if b[3]>b[0] else b
    if b[3]<=0: pass
    lp=[p if (pc.Area(p)>0)==(i==0) else p[::-1] for q in shapes for i,p in enumerate(q)]
    u=pc.Pyclipper();u.AddPaths(lp,pc.PT_SUBJECT,True)
    letter=u.Execute(pc.CT_UNION,pc.PFT_NONZERO,pc.PFT_NONZERO)
    def body(sub):
        c=pc.Pyclipper();c.AddPath([(int(x*SC),int(y*SC)) for x,y in((X0,Y0),(X1,Y0),(X1,Y1),(X0,Y1))],pc.PT_SUBJECT,True);c.AddPaths(sub,pc.PT_CLIP,True)
        return c.Execute(pc.CT_DIFFERENCE,pc.PFT_NONZERO,pc.PFT_NONZERO)
    B=body(letter)
    o=pc.PyclipperOffset(2,SC*1e-7*50);o.AddPaths(letter,pc.JT_ROUND,pc.ET_CLOSEDPOLYGON);G=o.Execute(1.0*SC)
    # the counters are bodies of their own
    outer=[p for p in letter if pc.Area(p)>0]
    X0i,Y0i,X1i,Y1i=X0+1,Y0+1,X1-1,Y1-1
    c=pc.Pyclipper();c.AddPath([(int(x*SC),int(y*SC)) for x,y in((X0i,Y0i),(X1i,Y0i),(X1i,Y1i),(X0i,Y1i))],pc.PT_SUBJECT,True);c.AddPaths(G,pc.PT_CLIP,True)
    cav=A(c.Execute(pc.CT_DIFFERENCE,pc.PFT_NONZERO,pc.PFT_NONZERO))
    e=10*A(B)-9*cav
    # without hollowing the counters
    o2=pc.PyclipperOffset(2,SC*1e-7*50);o2.AddPaths([p for p in outer],pc.JT_ROUND,pc.ET_CLOSEDPOLYGON);G2=o2.Execute(1.0*SC)
    c=pc.Pyclipper();c.AddPath([(int(x*SC),int(y*SC)) for x,y in((X0i,Y0i),(X1i,Y0i),(X1i,Y1i),(X0i,Y1i))],pc.PT_SUBJECT,True);c.AddPaths(G2,pc.PT_CLIP,True)
    e2=10*A(B)-9*A(c.Execute(pc.CT_DIFFERENCE,pc.PFT_NONZERO,pc.PFT_NONZERO))
    v=float(v);d=min(((v-x)/x for x in(e,e2)),key=abs)
    print('%-16s %.6f %.6f %.6f %.1e%s'%(n,v,e,e2,d,'  <<<' if abs(d)>1e-6 else ''))

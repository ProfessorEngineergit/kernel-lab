# text.py <case>: program with lettering
import sys
from fontTools.ttLib import TTFont
from fontTools.pens.recordingPen import DecomposingRecordingPen
F={'sans':'/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf','bold':'/usr/share/fonts/truetype/dejavu/DejaVuSans-Bold.ttf','serif':'/usr/share/fonts/truetype/dejavu/DejaVuSerif-Bold.ttf','mono':'/usr/share/fonts/truetype/dejavu/DejaVuSansMono.ttf','obl':'/usr/share/fonts/truetype/freefont/FreeSansOblique.ttf','inter':'/usr/share/fonts/opentype/inter/Inter-Thin.otf'}
def loops(font,ch,s,x0):
    f=TTFont(F[font]); gs=f.getGlyphSet(); n=f.getBestCmap()[ord(ch)]; p=DecomposingRecordingPen(gs); gs[n].draw(p)
    k=s/f['head'].unitsPerEm; T=lambda q:(q[0]*k+x0,q[1]*k)
    out=[];cur=None
    for op,a in p.value:
        if op=='moveTo': cur=[];st=pos=T(a[0])
        elif op=='lineTo':
            q=T(a[0])
            if max(abs(q[0]-pos[0]),abs(q[1]-pos[1]))>1e-9: cur.append(('l',[pos,q]))
            pos=q
        elif op=='curveTo': q=[T(z) for z in a]; cur.append(('s',[pos]+q)); pos=q[-1]
        elif op=='qCurveTo':
            pts=[T(z) if z else None for z in a]
            if pts[-1] is None:
                pts=pts[:-1]; m=((pts[-1][0]+pts[0][0])/2,(pts[-1][1]+pts[0][1])/2); st=pos=m; pts.append(m); cur=[]
            off,end=pts[:-1],pts[-1]
            for i,c in enumerate(off):
                q=end if i==len(off)-1 else ((c[0]+off[i+1][0])/2,(c[1]+off[i+1][1])/2)
                cur.append(('s',[pos,((pos[0]+2*c[0])/3,(pos[1]+2*c[1])/3),((q[0]+2*c[0])/3,(q[1]+2*c[1])/3),q])); pos=q
        elif op in('closePath','endPath'):
            if max(abs(st[0]-pos[0]),abs(st[1]-pos[1]))>1e-9: cur.append(('l',[pos,st]))
            out.append(cur)
    out=[o for o in out if o]
    return out,gs[n].width*k
def poly(l):
    r=[]
    for t,p in l:
        if t=='l': r.append(p[0])
        else:
            for i in range(8):
                u=i/8;q=p[:]
                while len(q)>1:q=[((1-u)*a[0]+u*b[0],(1-u)*a[1]+u*b[1]) for a,b in zip(q,q[1:])]
                r.append(q[0])
    return r
def area(p): return sum(a[0]*b[1]-a[1]*b[0] for a,b in zip(p,p[1:]+p[:1]))/2
def inside(q,p):
    c=False
    for a,b in zip(p,p[1:]+p[:1]):
        if (a[1]>q[1])!=(b[1]>q[1]) and q[0]<(b[0]-a[0])*(q[1]-a[1])/(b[1]-a[1])+a[0]: c=not c
    return c
def seg(l): return ' '.join((t+' ' if t=='l' else 's %d '%len(p))+' '.join('%.12g %.12g'%q for q in p) for t,p in l)
def text(font,s,size,frame,h,x=0,taper=' 0'):
    """extrusions, one per island; frame 'ox oy oz nx ny nz xx xy xz'"""
    r=[]
    for ch in s:
        if ch==' ': x+=size*.3; continue
        ls,w=loops(font,ch,size,x); x+=w
        ps=[poly(l) for l in ls]; big=[sum(inside(p[0],q) for j,q in enumerate(ps) if j!=i)%2==0 for i,p in enumerate(ps)]
        for i in range(len(ls)):
            if not big[i]: continue
            hs=[j for j in range(len(ls)) if not big[j] and inside(ps[j][0],ps[i])]
            r.append('extrude P %s %d %s %.12g%s'%(frame,1+len(hs),' '.join('%d %s'%(len(ls[j]),seg(ls[j])) for j in [i]+hs),h,taper))
    return r,x
def prog(steps): return '1 1e12 %d %d\n'%(len(steps)-1,len(steps))+'\n'.join(steps)+'\n'
if __name__=='__main__':
    import os
    out=sys.argv[1]
    def put(n,st): open(os.path.join(out,n+'.in'),'w').write(prog(st))
    TX={'sans':'Bezier 2026','bold':'Rg&8@','serif':'Quaffe','mono':'{0}%$','obl':'Rapid Sx','inter':'Gewinde'}
    for fo,s in TX.items():
        for sz in (4,12):
            tag='%s%d'%(fo,sz); W=sz*.75*len(s)+8
            # engraved in a plate, raised on it, cut through
            for nm,z,h,op in (('eng',4.2,.8,'cut'),('emb',4.6,1.0,'fuse'),('thru',-1,7,'cut')):
                t,x=text(fo,s,sz,'0 %g %g 0 0 1 1 0 0'%(sz*.4,z),h)
                pl='box -3 0 0 %.6g %.6g 5'%(x+3,sz*1.6); st=[pl]+t
                if op=='cut': st.append('cutMany 0 %d %s'%(len(t),' '.join(str(i+1) for i in range(len(t)))))
                else:
                    a=0
                    for i in range(len(t)): st.append('fuse %d %d'%(a,i+1)); a=len(st)-1
                put('%s-%s'%(tag,nm),st); base=st
                if nm=='eng': put(tag+'-eng-shell',st+['shell %d 1 1 %.6g %.6g 0'%(len(st)-1,x/2,sz*.8)])
                if nm=='eng': put(tag+'-eng-chamf',st+['chamfer %d 0.3 1 %.6g 0 5'%(len(st)-1,x/2)])
            # round a cylinder: cut along its axis' normal
            t,x=text(fo,s[:3],sz,'-20 %g 0 0 -1 0 0 0 1'%(-sz*.35) if 0 else '%g -30 %g 0 -1 0 1 0 0'%(-sz*1.0,-sz*.35),-12)
            put(tag+'-cyl',['cylinder 0 0 -20 0 0 1 20 40']+t+['cutMany 0 %d %s'%(len(t),' '.join(str(i+1) for i in range(len(t))))])

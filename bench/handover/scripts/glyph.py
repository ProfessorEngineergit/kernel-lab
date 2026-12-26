# glyph.py <font> <char> <size> <depth> <t> <top|bottom>: a box with one engraved letter, hollowed
import sys; sys.argv,a=sys.argv[:1],sys.argv[1:]
exec(open('/tmp/kl/text.py').read().split("if __name__")[0])
fo,ch,sz,d,t,mode=a[0],a[1],float(a[2]),float(a[3]),float(a[4]),a[5]
H=10; e,x=text(fo,ch,sz,'0 0 %g 0 0 1 1 0 0'%(H-d if d>0 else H-1),2 if d<=0 and 0 else (d+1 if d>0 else 1-d))
st=['box -8 -8 0 %.6g %.6g %g'%(x+8,sz+8,H)]+e
if d>0: st.append('cutMany 0 %d %s'%(len(e),' '.join(str(i+1) for i in range(len(e)))))
else:
    k=0
    for i in range(len(e)): st.append('fuse %d %d'%(k,i+1)); k=len(st)-1
if t: st.append('shell %d %g 1 %.6g -6 %g'%(len(st)-1,t,x/2,0))
print(prog(st),end='')

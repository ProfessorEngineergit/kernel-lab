import sys
sys.argv=['x']
src=open('/tmp/kl/text.py').read().split("if __name__")[0]; exec(src)
D='/tmp/kl/gt/'
def one(fo,ch,sz,d,t,name):
    H=10; e,x=text(fo,ch,sz,'0 0 %g 0 0 1 1 0 0'%(H-d if d>0 else H-1),d+1 if d>0 else 1-d)
    st=['box -8 -8 0 %.6g %.6g %g'%(x+8,sz+8,H)]+e
    if d>0: st.append('cutMany 0 %d %s'%(len(e),' '.join(str(i+1) for i in range(len(e)))))
    else:
        k=0
        for i in range(len(e)): st.append('fuse %d %d'%(k,i+1)); k=len(st)-1
    st.append('shell %d %g 1 %.6g -6 0'%(len(st)-1,t,x/2))
    open(D+name+'.in','w').write(prog(st))
for ch in 'ABCDGJOPQRSUaebcdfghjmnopqrstu0235689&@':
    c={'&':'amp','@':'at'}.get(ch,ch+('u' if ch.isupper() else ''))
    one('sans',ch,12,12,1,'sans-%s-thru'%c); one('serif',ch,12,12,1,'serif-%s-thru'%c)

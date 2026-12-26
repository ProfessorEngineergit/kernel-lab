import collections,re,sys
c=collections.defaultdict(lambda:[0]*6)
for l in open(sys.argv[1]):
    p=l.rstrip('\n').split('|')
    if len(p)<4: continue
    k=re.sub(r"^\d+","",p[1]).split("-")[0]; a=p[2]=='ok'; b=p[3]=='ok'; x=c[k]
    x[0]+=1; x[1]+=a; x[2]+=b; x[3]+=b and not a; x[4]+=a and b and 'DIFF' in l; x[5]+='INVALID' in p[2]
print('op all ours occt occt-only both-differ ours-invalid')
for k,x in sorted(c.items()): print(k,*x)

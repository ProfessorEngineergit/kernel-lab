# bal.sh bin set-prefix model kind(turned|shifted) : volume balance of the booleans with a copy
S=/tmp/kl; cd /opt/kernel-lab/bench; b=/dev/shm/bal_$3_$4; src=cut-$4-copy
node src/dump.ts $2/$3/$src 1 > $b.cut.in || exit; for o in fuse intersect; do sed "s/^cut /$o /" $b.cut.in > $b.$o.in; done
sed '/^cut /d' $b.cut.in > /dev/null; for o in cut fuse intersect; do timeout 60 $1 ../corpus $b.$o.brep < $b.$o.in 2>&1 | tail -1 | grep -q ^ok || { echo "$3 $4 $o refused"; rm -f $b.$o.brep; }; done
f=$(grep -m1 ^import $b.cut.in | cut -d' ' -f2); printf "1 1 0 1\nimport $f\n" > $b.i.in; $1 ../corpus $b.i.brep < $b.i.in >/dev/null 2>&1
python3 - $3 $4 $b <<'P'
import subprocess,sys,os
m,k,b=sys.argv[1:]
v={}
for o in ('i','cut','fuse','intersect'):
    p=f'{b}.{o}.brep'
    if os.path.exists(p): v[o]=float(subprocess.run(['tools/tightvol',p],capture_output=True,text=True).stdout.split()[0])
V=v['i']; r=[f'V {V:.8g}']
if 'cut' in v and 'intersect' in v: r.append(f"cut+common-V {(v['cut']+v['intersect']-V)/V:.1e}")
if 'fuse' in v and 'intersect' in v: r.append(f"fuse+common-2V {(v['fuse']+v['intersect']-2*V)/V:.1e}")
if 'fuse' in v and 'cut' in v: r.append(f"fuse-cut-V {(v['fuse']-v['cut']-V)/V:.1e}")
print(m,k,*r)
P

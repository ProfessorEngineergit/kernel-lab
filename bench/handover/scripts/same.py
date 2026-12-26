# same.py <old> <new> <program>: a line if the last result differs
import subprocess,sys,os
S='/tmp/kl/bzk-run-'
def run(r,p):
    try: o=subprocess.run([S+r,'../corpus',f'/dev/shm/sm{os.getpid()}'],stdin=open(p),capture_output=True,text=True,timeout=60,env={**os.environ,'BZK_APP':'1','BZK_PRINT_VOL':'1'})
    except subprocess.TimeoutExpired: return 'timeout',''
    l=o.stdout.strip().split('\n')[-1]
    f=f'/dev/shm/sm{os.getpid()}'; d=''
    if l.startswith('ok') and os.path.exists(f): import hashlib; d=hashlib.md5(open(f,'rb').read()).hexdigest()
    return (l.split()[0] if l.startswith('ok') else l[:110]),d
a,b=run(sys.argv[1],sys.argv[3]),run(sys.argv[2],sys.argv[3])
if a!=b: print(os.path.basename(sys.argv[3]),a[0],'->',b[0],'(other solid)' if a[0]==b[0]=='ok' else '',flush=True)
try: os.remove(f'/dev/shm/sm{os.getpid()}')
except OSError: pass

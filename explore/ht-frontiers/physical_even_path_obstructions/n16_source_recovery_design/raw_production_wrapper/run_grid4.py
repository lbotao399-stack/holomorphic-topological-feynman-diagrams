#!/usr/bin/env python3
import argparse, fcntl, hashlib, json, os, re, selectors, shutil, subprocess, tempfile, time
from pathlib import Path

WORKER_SHA='2d49519886a3d78802c645054737d515e81d70f4abcaa8cf580f13d1563e587a'
LIMIT=150*1024*1024

def digest(b): return hashlib.sha256(b).hexdigest()
def encode(x): return json.dumps(x,separators=(',',':'),sort_keys=True).encode()+b'\n'
def fsdir(d):
    fd=os.open(d,os.O_RDONLY)
    try: os.fsync(fd)
    finally: os.close(fd)
def atomic(path,data):
    with tempfile.NamedTemporaryFile(dir=path.parent,prefix='.atomic.',delete=False) as f:
        tmp=Path(f.name); f.write(data); f.flush(); os.fsync(f.fileno())
    tmp.replace(path); fsdir(path.parent)

def tileinfo(start,count,side,worker_sha):
    return dict(kind='r4-proof-grid-v1',start=start,count=count,side=side,degreeB=6,
                sourcePowers=[0,1,2],workerSHA=worker_sha)
def validate(row,j,side):
    if set(row)!={'index','X','a','d','q'} or row['index']!=j: raise ValueError('row index/keys')
    if row['X']!=[str(j//side**i%side) for i in (3,2,1,0)]: raise ValueError('row coordinates')
    for n in ('a','d'):
        if not isinstance(row[n],str) or not re.fullmatch('[1-9][0-9]*',row[n]):raise ValueError('Gram sign/encoding')
    if len(row['q'])!=3 or any(len(v)!=7 for v in row['q']): raise ValueError('coefficient shape')
    for v in row['q']:
        if any(not isinstance(c,str) or not re.fullmatch('0|-?[1-9a-z][0-9a-z]*',c) for c in v):
            raise ValueError('base36 encoding')
def rowbytes(row): return encode(dict(row=row,sha=digest(encode(row))))
def scan(p,h,closed=False):
    raw=p.read_bytes()
    good=raw[:raw.rfind(b'\n')+1]
    lines=good.splitlines()
    if not lines or lines[0]!=encode(h).rstrip(b'\n'): raise ValueError('header mismatch')
    if len(lines)-1>h['count'] or (closed and (len(lines)-1!=h['count'] or raw!=good)):
        raise ValueError('wrong tile length')
    for j,s in enumerate(lines[1:],h['start']):
        packet=json.loads(s)
        validate(packet['row'],j,h['side'])
        if rowbytes(packet['row']).rstrip(b'\n')!=s:raise ValueError('row digest/canonical bytes')
    if raw!=good: atomic(p,good) # only open stage may have an interrupted final append
    return len(lines)-1,digest(good)
def initialize(out,h):
    stem=f"tile_{h['start']:05d}"
    stage,closed,seal=(out/(stem+s) for s in ('.stage','.jsonl','.sha256'))
    if closed.exists():
        if stage.exists() or not seal.exists(): raise ValueError('inconsistent closed tile')
        n,sha=scan(closed,h,True)
        if seal.read_text()!=sha+'\n': raise ValueError('closed digest mismatch')
        return stage,closed,seal,n,True
    if not stage.exists():
        if seal.exists(): raise ValueError('orphan tile seal')
        atomic(stage,encode(h))
    n,_=scan(stage,h)
    if seal.exists() and (n!=h['count'] or seal.read_text()!=digest(stage.read_bytes())+'\n'):
        raise ValueError('unmatched seal with staged tile')
    return stage,closed,seal,n,False
def finish(stage,closed,seal,h):
    n,sha=scan(stage,h,True)
    if not seal.exists(): atomic(seal,(sha+'\n').encode())
    elif seal.read_text()!=sha+'\n': raise ValueError('resume seal differs')
    stage.replace(closed); fsdir(closed.parent)
    return sha
def fill(worker,stage,h,n,deadline,lockfd):
    start=h['start']
    env=dict(os.environ,NODE_OPTIONS='',EVEN_PROBE_PRIME='1000003',OMP_NUM_THREADS='1',
             OPENBLAS_NUM_THREADS='1',UV_THREADPOOL_SIZE='1')
    args=['node','--v8-pool-size=1','--max-old-space-size=256',str(worker),
          *map(str,range(start+n,start+h['count']))]
    p=subprocess.Popen(args,stdout=subprocess.PIPE,env=env,pass_fds=(lockfd,))
    buf=b''; final=None
    try:
        with selectors.DefaultSelector() as sel, stage.open('ab') as f:
            sel.register(p.stdout,selectors.EVENT_READ)
            while True:
                remaining=deadline-time.monotonic()
                if remaining<=0 or not sel.select(remaining):raise TimeoutError('tile stopped at global deadline')
                block=os.read(p.stdout.fileno(),65536)
                if not block: break
                buf+=block
                while b'\n' in buf:
                    line,buf=buf.split(b'\n',1)
                    if n>=h['count']:raise ValueError('unexpected extra row')
                    row=json.loads(line); validate(row,start+n,h['side'])
                    n+=1
                    if n==h['count']:final=rowbytes(row)
                    else: f.write(rowbytes(row)); f.flush(); os.fsync(f.fileno())
                if len(buf)>65536:raise ValueError('unterminated or overlong row')
        if buf or p.wait(timeout=max(.01,deadline-time.monotonic())) or n!=h['count']:
            raise RuntimeError('worker exit or row count failure')
        assert final is not None
        with stage.open('ab') as f: f.write(final); f.flush(); os.fsync(f.fileno())
    finally:
        if p.poll() is None: p.kill(); p.wait()

def main():
    p=argparse.ArgumentParser()
    p.add_argument('--authorize-full-raw-grid',action='store_true',required=True)
    p.add_argument('out',type=Path)
    a=p.parse_args()
    if not __debug__:p.error('normal Python with assertions required')
    worker=Path(__file__).with_name('worker.cjs').resolve()
    if digest(worker.read_bytes())!=WORKER_SHA:p.error('bad worker SHA')
    out=a.out.resolve()
    out.mkdir(mode=0o700,exist_ok=True)
    with open(out/'run.lock','a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        os.sched_setaffinity(0,{min(os.sched_getaffinity(0))})
        if os.nice(0)<10:os.nice(10-os.nice(0))
        deadline=time.monotonic()+90*60
        allhash=[]
        tiles={f'tile_{i:05d}' for i in range(0,11**4,16)}
        if any(x.name.startswith('tile_') and (x.stem not in tiles or x.suffix not in ('.stage','.jsonl','.sha256')) for x in out.iterdir()):
            raise ValueError('noncanonical tile inventory')
        for j in range(0,11**4,16):
            if time.monotonic()>=deadline:raise TimeoutError('90-minute invocation cap')
            used=sum(x.stat().st_size for x in out.iterdir() if x.is_file())
            if used+2*1024*1024>=LIMIT or shutil.disk_usage(out).free <= LIMIT-used+32*1024*1024:
                raise OSError('150 MiB staging cap / 32 MiB minimum remaining headroom')
            h=tileinfo(j,min(16,11**4-j),11,WORKER_SHA)
            stage,closed,seal,n,done=initialize(out,h)
            if not done:
                if n<h['count']:fill(worker,stage,h,n,deadline,lock.fileno())
                finish(stage,closed,seal,h)
            allhash.append(f"{seal.read_text().strip()}  {closed.name}\n")
        manifest=''.join(allhash).encode()
        if (out/'tiles.sha256').exists() and (out/'tiles.sha256').read_bytes()!=manifest:
            raise ValueError('previous final digest manifest changed')
        atomic(out/'tiles.sha256',manifest)
if __name__=='__main__':main()

#!/usr/bin/env python3
"""Opt-in single-core exploratory 6-point run; never a raw/tile producer."""
from pathlib import Path
import argparse
import hashlib
import json
import os
import resource
import subprocess
import tempfile
import time

SHA = "eab0ddc95b6295c4ed46926f1d905bf153c0d9fad8ceac42cf28852db08fae2e"
POINTS = [(0,0,0,0), (10,10,10,10), (0,10,1,9),
          (10,0,9,1), (7,3,2,8), (11,4,13,6)]
PRIMES = (1000003, 1000033)
NODE = """const file=process.argv[1];
const x=process.argv.slice(2).map(BigInt);
console.log(JSON.stringify(require(file).checkPoint(x)));"""
def atomic(root, name, data):
    with tempfile.NamedTemporaryFile(dir=root, delete=False, mode='w') as f:
        tmp=Path(f.name)
        json.dump(data,f,sort_keys=True)
        f.write('\n')
        f.flush()
        os.fsync(f.fileno())
    tmp.replace(root/name)
    fd=os.open(root,os.O_RDONLY)
    try: os.fsync(fd)
    finally: os.close(fd)

def main():
    p=argparse.ArgumentParser()
    p.add_argument('--authorize-exact-six-point-pilot', action='store_true', required=True)
    p.add_argument('new_output_dir',type=Path)
    a=p.parse_args()
    if not __debug__: p.error('normal Python with assertions required')
    candidate=Path(__file__).with_name('candidate_unlaunched.cjs').resolve()
    if hashlib.sha256(candidate.read_bytes()).hexdigest()!=SHA: p.error('candidate hash differs')
    out=a.new_output_dir
    out.mkdir(mode=0o700)     # exactly one fresh run; no resume or stale observations
    cpu=min(os.sched_getaffinity(0))
    os.sched_setaffinity(0,{cpu})
    if os.nice(0)<12: os.nice(12-os.nice(0))
    deadline=time.monotonic()+90
    atomic(out,'manifest.json',dict(points=POINTS,primes=PRIMES,candidateSHA=SHA,cpu=cpu,
                                  totalSeconds=90,perCallSeconds=12,v8OldMiB=256,rssAcceptMiB=384))
    for j,x in enumerate(POINTS):
        for prime in PRIMES:
            remaining=deadline-time.monotonic()
            try:
                if remaining<=0: raise TimeoutError('combined deadline before next call')
                env=dict(os.environ,EVEN_PROBE_PRIME=str(prime),OMP_NUM_THREADS='1',
                         OPENBLAS_NUM_THREADS='1',UV_THREADPOOL_SIZE='1',NODE_OPTIONS='')
                started=time.monotonic()
                r=subprocess.run(['node','--v8-pool-size=1','--max-old-space-size=256',
                                  '-e',NODE,str(candidate),*map(str,x)],
                                 env=env,capture_output=True,text=True,timeout=min(12,remaining))
                expected=dict(prime=prime,widths=list(map(str,x)),checkedChannels=8)
                rss=resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss
                record=dict(stdout=r.stdout,stderr=r.stderr,code=r.returncode,prime=prime,
                            widths=x,wallSeconds=time.monotonic()-started,maxChildKiB=rss)
                good=False
                if r.returncode==0 and rss<=384*1024:
                    try: good=json.loads(r.stdout)==expected
                    except json.JSONDecodeError: pass
                atomic(out,f'{j:02d}.{prime}.json',dict(record,passExact=good))
                if not good: raise RuntimeError('bad exact receipt, process status, or RSS above acceptance bound')
            except Exception as e:
                atomic(out,'FAILED.json',dict(point=j,prime=prime,error=repr(e)))
                raise
    atomic(out,'COMPLETE.json',dict(status='PASS',checks=12,candidateSHA=SHA))
if __name__=='__main__': main()

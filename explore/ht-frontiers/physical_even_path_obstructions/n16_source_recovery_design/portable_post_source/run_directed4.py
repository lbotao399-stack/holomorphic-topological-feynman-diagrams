#!/usr/bin/env python3
"""Separately authorized contraction, cannot publish a partial or overwritten box."""
import argparse,fcntl,hashlib,json,os,re,shutil,subprocess,tempfile,time
from pathlib import Path
from accept_r4_box import TAGS,MOM,verify_prepared,box,sha
from stage_directed import BASELINE_ENV,BASELINE_NAME
BASE=Path(__file__).resolve().parent

def atomic(path, data):
    with path.open('xb') as f:f.write(data);f.flush();os.fsync(f.fileno())
def sync(d):
    fd=os.open(d,os.O_RDONLY)
    try:os.fsync(fd)
    finally:os.close(fd)
def check_manifest(root,p):
    for line in p.read_text().splitlines():
        h,n=line.split('  '); n=Path(n)
        assert not n.is_absolute() and '..' not in n.parts and sha(root/n)==h,n

def main():
    p=argparse.ArgumentParser()
    p.add_argument('--authorized-directed-only',action='store_true',required=True)
    p.add_argument('post',type=Path)
    p.add_argument('shared',type=Path)
    a=p.parse_args()
    if not __debug__:p.error('assertions required')
    prep,shared=a.post.resolve(),a.shared.resolve()
    check_manifest(BASE,BASE/'DIRECTED_SHA256SUMS')
    check_manifest(BASE,BASE/'POST_SHA256SUMS')
    check_manifest(shared,BASE/'directed_deps.sha256')
    with open(prep/'directed.lock','a') as l:
      fcntl.flock(l,fcntl.LOCK_EX|fcntl.LOCK_NB)
      accepted=prep/'directed_accepted'
      if accepted.exists():raise SystemExit('accepted box already exists; untouched')
      verify_prepared(prep,shared)
      if shutil.disk_usage(prep).free<128*1024**2:raise OSError('reserve 128 MiB before directed launch')
      cpu=min(os.sched_getaffinity(0));os.sched_setaffinity(0,{cpu})
      if os.nice(0)<10:os.nice(10-os.nice(0))
      d=Path(tempfile.mkdtemp(prefix='directed_stage_',dir=prep))
      env=dict(os.environ,OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1',
               UV_THREADPOOL_SIZE='1',PYTHONDONTWRITEBYTECODE='1',PYTHONOPTIMIZE='',NODE_OPTIONS='')
      # Explicitly overwrite any ambient baseline setting after exact hash verification.
      env[BASELINE_ENV]=str(shared/BASELINE_NAME)
      end=time.monotonic()+45*60
      def run(args,log):
          remaining=end-time.monotonic()
          if remaining<=0:raise TimeoutError('45-minute global cap')
          with (d/log).open('xb') as stream:
              subprocess.run(args,cwd=d,env=env,stdout=stream,stderr=subprocess.STDOUT,
                             timeout=min(5*60,remaining),check=True,pass_fds=(l.fileno(),))
      t1=shared/'ht_even_definite_newton_20261221'
      for filename in ('moments_eval_portable.py',MOM+'.npy',MOM+'.receipt.json',
                       *(f'newton{k}.json' for k in TAGS)):
          (d/filename).symlink_to(os.path.relpath(prep/filename,d))
      for tag in TAGS:
          run(['node','--v8-pool-size=1','--max-old-space-size=256',str(t1/'envelope.cjs'),
               f'newton{tag}.json'],f'envelope_{tag}.log')
          run(['python3',str(d/'moments_eval_portable.py'),'eval',str(t1/'nodes.json'),
               '90,95,95,110',tag],f'moments_{tag}.log')
      z=box(prep,shared,d)
      atomic(d/'coefficient_box.json',json.dumps(z,sort_keys=True).encode()+b'\n')
      names=sorted({*z['pins'],'coefficient_box.json'})
      seal=''.join(f'{sha(d/n)}  {n}\n' for n in names)
      atomic(d/'DIRECTED_ACCEPTED.sha256',seal.encode())
      for n in names:
          if not (d/n).is_symlink():
              with (d/n).open('rb') as fd:os.fsync(fd.fileno())
      sync(d)
      if accepted.exists():raise RuntimeError('accept destination already present')
      d.rename(accepted)
      sync(prep)
      print(json.dumps(dict(accepted=str(accepted),boxSHA=sha(accepted/'coefficient_box.json')),sort_keys=True))
if __name__=='__main__':main()

"""Exact finite cubic-source modes on an immutable packed state archive."""
import argparse
from fractions import Fraction as F
import hashlib,json,multiprocessing as mp
from math import factorial,prod
from time import monotonic
import numpy as np
from hepp_w5_source_cubic_physical_runner import evaluate

def mode(n):
    at=monotonic()
    value=evaluate(st,co,n)
    return n,value,monotonic()-at

if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("state_file")
    p.add_argument("--sha256",required=True)
    p.add_argument("--count",required=True,type=int)
    p.add_argument("--workers",default=2,type=int)
    p.add_argument("--completed-json",default="{}")
    a=p.parse_args()
    assert 1<=a.count<=80 and 1<=a.workers<=4
    with open(a.state_file,"rb") as f:
        assert hashlib.file_digest(f,"sha256").hexdigest()==a.sha256
    with np.load(a.state_file,allow_pickle=False) as f:
        assert str(f["source_tag"])=="cubic-S-plus-tA-source-20261221"
        st=f["states"];co=f["coef"]
    assert st.dtype==np.uint8 and co.dtype==np.int64 and st.shape[1]==10 and len(st)==len(co)
    seen={int(n):F(v) for n,v in json.loads(a.completed_json).items()}
    D0=480*prod(range(1,16,2))**5*2**14*factorial(14)
    def assert_scale(n,v):
        assert n>=0
        y=(2*n+15)**2
        d=y*y*prod((y-r*r)**(3 if r%2 else 5) for r in range(1,15))
        assert (D0*d*v).denominator==1,n
    for n,v in seen.items():assert_scale(n,v)
    with mp.get_context("fork").Pool(a.workers,maxtasksperchild=1) as pool:
        for n,v,t in pool.imap_unordered(mode,[i for i in range(a.count) if i not in seen],chunksize=1):
            assert_scale(n,v);seen[n]=v
            print("CUBIC_PHYSICAL_EXACT_MODE",n,str(v),"seconds",round(t,2),"progress",len(seen),flush=True)
    assert set(range(a.count))<=set(seen)
    print("CUBIC_PHYSICAL_MODE_ARCHIVE_JSON",json.dumps({str(n):str(v) for n,v in sorted(seen.items())}),flush=True)

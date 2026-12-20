#!/usr/bin/env python3
"""Optional deterministic annihilation check on cached q17 base rows, no factor."""
import argparse
from hashlib import sha256
import numpy as np
from k5_project_free_csr import csr_rows, prepare

def zero_on_cached_kernel(E,n,rows,p=1009,tile=64):
    assert tile>0
    f,work=prepare(E,n,p)
    A=csr_rows(rows,n,p)
    for lo in range(0,len(f),tile):
        hi=min(len(f),lo+tile)
        X=np.zeros((n,hi-lo),dtype=np.int64)
        X[np.asarray(f[lo:hi],dtype=np.int32),np.arange(hi-lo)]=1
        for i,J,C in work:
            if len(J):X[i]=(-(C @ X[J]))%p
        if ((A @ X)%p).any():return False
    return True

def main(path,tile):
    from k5_q15_geometry import enumeration,direct_kind
    from k5_q17_matching_probe import original_rows,local_peel,residual_rows,matching_basis
    from k5_q17_instrumentation import load_checked
    from k5_echelon_npz import rows_hash
    n=17;p=1009
    D=sorted(enumeration(n));ix={a:i for i,a in enumerate(D)}
    fix={i for i,a in enumerate(D) if direct_kind(a,n)}
    R=sorted(set(original_rows(D,ix,fix)))
    active,_=local_peel(R,len(D),fix)
    left,_,residual=residual_rows(R,active)
    del R
    E=load_checked(path,D,left,residual,n,p)
    B=matching_basis(residual,len(left))
    assert len(left)==52411 and len(E)==51219 and len(B)==52385
    print("matching selected origin SHA256",rows_hash(B),flush=True)
    assert zero_on_cached_kernel(E,len(left),B,p,tile)
    print("all 52385 matched original position rows annihilate the 1192-column cached kernel",flush=True)
    print("row-space equality additionally uses independent exact rank lower bound 51219 from factor receipt")

if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--cache",required=True)
    p.add_argument("--tile",type=int,default=64)
    a=p.parse_args()
    main(a.cache,a.tile)

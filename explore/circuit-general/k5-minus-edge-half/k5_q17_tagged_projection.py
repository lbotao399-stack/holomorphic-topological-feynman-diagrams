
"""Exact q17 projection with a tagged stream of all lower q15 shift rows."""
from itertools import chain
from hashlib import sha256
import json

import numpy as np
from scipy.sparse import vstack

from k5_project_free_csr import project_csr,csr_rows,pivot_witness
from k5_q17_projected_completion import literal_border
from k5_q17_shift_sketch import lower_shifts,position_rows,sketch,materialize


def iter_rows(residual,where,ix,mode):
    assert mode in ("position","all")
    part=position_rows(residual)
    return chain(part,lower_shifts(where,ix,15)) if mode=="all" else part


def selected_rows(residual,where,ix,mode,seed,buckets,selection):
    """Regenerate only contributors to the selected sketch-bucket identifiers."""
    return materialize(iter_rows(residual,where,ix,mode),seed,buckets,selection)


def try_tagged(ech,left,where,ix,residual,*,mode="all",seed=173,tile=64,
               excess=128,p=1009,buckets=None):
    n=len(left);k=n-len(ech)
    assert all(ix[i]==j for j,i in enumerate(left))
    if buckets is None:buckets=k+excess
    literal,spec=literal_border(where,ix)
    A,meta=sketch(iter_rows(residual,where,ix,mode),n,buckets,p,seed)
    if mode=="all":
        assert meta["counts"]["S"]==728728
    assert meta["counts"].get("P",0)==len(residual)
    A=vstack([A,csr_rows(literal,n,p)],format="csr")
    free,Y=project_csr(ech,n,A,p,tile)
    cols={i:j for j,i in enumerate(free)}
    sat=[cols[ix[where[a]]] for a,_,_,_,_ in spec]
    assert (Y[-26:,sat]==np.eye(26)).all()
    if mode=="position":assert (Y[:-26,sat]==0).all()
    rows,cid,det=pivot_witness(Y,p)
    yy=np.ascontiguousarray(Y,dtype="<i2")
    meta.update({"mode":mode,"tile":tile,"free_columns":k,"projected_shape":list(Y.shape),
                 "projected_sha256":sha256(memoryview(yy).cast("B")).hexdigest(),
                 "rank":len(rows),"minor_det_mod_p":det,
                 "minor_rows_in_pivot_order":rows,"minor_columns":cid,
                 "selected_buckets":sorted(r for r in rows if r<buckets),
                 "selected_literal_border":sorted(r-buckets for r in rows if r>=buckets)})
    print("TAGGED_PROJECTED_WITNESS",json.dumps(meta,sort_keys=True),flush=True)
    if len(rows)==k:
        print("GF_WITNESS_FULL",n,n,"projected",k,k,flush=True)
    else:
        print("TAGGED_PROJECTED_PARTIAL",len(rows),k,"total_rank_lower_bound",len(ech)+len(rows),flush=True)
    return meta


if __name__=="__main__":
    from k5_q17_projected_completion import marked_border_specs
    cases=marked_border_specs()
    assert len(cases)==26
    print("import-only integration; 26 literal marked-border specifications checked")

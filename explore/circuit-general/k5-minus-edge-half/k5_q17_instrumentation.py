
"""Small q17 integration helpers: checked archive and exact tagged projection."""
import argparse
import json
from pathlib import Path
import tempfile
import os

from k5_echelon_npz import label_hash,rows_hash,save_tmp,read_npz


def options():
    P=argparse.ArgumentParser()
    P.add_argument("--preprocess-only",action="store_true")
    P.add_argument("--save-echelon",metavar="/tmp/FILE.npz")
    P.add_argument("--load-echelon",metavar="/tmp/FILE.npz")
    P.add_argument("--tagged-project",action="append",choices=("position","all"))
    P.add_argument("--tagged-seed",action="append",type=int)
    P.add_argument("--tagged-tile",type=int,default=64)
    P.add_argument("--tagged-excess",type=int,default=128)
    P.add_argument("--tagged-buckets",type=int)
    P.add_argument("--projection-manifest",metavar="/tmp/FILE.json")
    return P.parse_args()


def tmp_path(path,suffix):
    p=Path(path).resolve()
    assert p.is_relative_to(Path("/tmp")) and p.suffix==suffix
    return p


def load_checked(path,dom,left,residual,n,p):
    labels=[dom[j] for j in left]
    eql,got,ctx,h=read_npz(tmp_path(path,".npz"),
                           expected_label_sha=label_hash(labels,n//2),
                           expected_rows_sha=rows_hash(residual),expected_p=p,expected_pole_n=n)
    assert labels==[tuple(map(int,v)) for v in got]
    print("LOADED_ECHELON",len(eql),len(left),h,flush=True)
    return eql


def write_manifest(path,metadata):
    target=tmp_path(path,".json")
    f=tempfile.NamedTemporaryFile(mode="w",encoding="utf-8",dir=target.parent,
                                  prefix=target.name+".",delete=False)
    try:
        with f:
            json.dump(metadata,f,sort_keys=True,indent=2)
            f.write("\n");f.flush();os.fsync(f.fileno())
        os.replace(f.name,target)
    except BaseException:
        Path(f.name).unlink(missing_ok=True)
        raise


def after_factor(args,ech,dom,left,where,ix,residual,n,p):
    if not (args.save_echelon or args.tagged_project):return False
    labels=[dom[j] for j in left]
    rh=rows_hash(residual)
    lh=label_hash(labels,n//2)
    if n==17 and p==1009:
        assert len(left)==52411 and len(residual)==532341
        assert lh=="ad8e612136a4cb47e6badbe1f12679b1ed047b5bc7234f4d576fd49d1c43d7e7"
        assert rh=="a229c05524f29048a696f8ab1f4648e75a3cd7d7048b8da2e5e4a969c11a74f7"
    print("PROJECTION_CONTEXT",len(left),len(residual),len(ech),lh,rh,flush=True)
    if args.save_echelon:
        c,h=save_tmp(tmp_path(args.save_echelon,".npz"),ech,labels,rh,p=p,pole_n=n)
        print("SAVED_ECHELON",c,h,flush=True)
    if not args.tagged_project:return False
    assert n==17 and p==1009
    from k5_q17_tagged_projection import try_tagged
    meta=[]
    for mode in args.tagged_project:
        for seed in args.tagged_seed or (173,):
            z=try_tagged(ech,left,where,ix,residual,mode=mode,seed=seed,
                         tile=args.tagged_tile,excess=args.tagged_excess,p=p,buckets=args.tagged_buckets)
            z.update({"label_sha256":lh,"rows_sha256":rh,"base_pivot_count":len(ech),
                      "base_residual_dimension":len(left),"base_projected_rows":len(residual)})
            meta.append(z)
            if args.projection_manifest:write_manifest(args.projection_manifest,meta)
            if z["rank"]==z["free_columns"]:return True
    return True

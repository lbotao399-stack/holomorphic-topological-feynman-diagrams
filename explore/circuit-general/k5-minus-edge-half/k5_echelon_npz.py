
"""Non-pickle NPZ archive for an exact normalized finite-field echelon."""
from hashlib import sha256
import io
import json
import os
from pathlib import Path
import tempfile

import numpy as np


SCHEMA="k5-ech-npz-v1"
ARRAYS=("pivots","offsets","columns","coefficients","orbit_labels")
TYPES=(np.dtype("<i4"),np.dtype("<i8"),np.dtype("<i4"),np.dtype("<i2"),np.dtype("u1"))


def label_hash(labels,cap=8):
    h=sha256()
    for j,a in enumerate(labels):
        z=tuple(map(int,a))
        h.update(f"{j}\t{''.join(map(str,z))}\t{int(z.count(cap)==5)}\n".encode("ascii"))
    return h.hexdigest()


def rows_hash(rows):
    h=sha256()
    for j,R in enumerate(rows):
        h.update((f"{j}\t"+",".join(f"{i}:{c}" for i,c in R)+"\n").encode("ascii"))
    return h.hexdigest()


def enc(context):
    return json.dumps(context,sort_keys=True,separators=(",",":")).encode("utf-8")


def digest(data,context):
    h=sha256()
    h.update(enc(context))
    for k in ARRAYS:
        x=np.ascontiguousarray(data[k])
        h.update(k.encode("ascii")+b"\0"+enc({"shape":list(x.shape),"dtype":x.dtype.str})+b"\0")
        h.update(memoryview(x).cast("B"))
    return h.hexdigest()


def pack(ech,labels,rows_sha,p=1009,pole_n=17):
    labels=np.ascontiguousarray(labels,dtype="u1")
    assert labels.ndim==2 and labels.shape[1]==10
    assert labels.min()>=1 and labels.max()<=pole_n//2
    n=len(labels)
    assert all(sum(map(int,a))==3*pole_n for a in labels)
    context={"schema":SCHEMA,"n":n,"p":p,"pole_n":pole_n,"pivot_count":len(ech),
             "label_sha256":label_hash(labels,pole_n//2),"rows_sha256":rows_sha}
    assert all(c in "0123456789abcdef" for c in rows_sha) and len(rows_sha)==64
    count=sum(len(R) for j,R in ech)
    pivot=np.empty(len(ech),dtype="<i4")
    offsets=np.empty(len(ech)+1,dtype="<i8")
    cols=np.empty(count,dtype="<i4"); coeff=np.empty(count,dtype="<i2")
    at=0;offsets[0]=0
    ids=set()
    for k,(j,R) in enumerate(ech):
        assert 0<=j<n and j not in ids
        ids.add(j);pivot[k]=j
        for i,c in sorted(R.items()):
            assert 0<=i<n and i not in ids and 0<c<p
            cols[at]=i;coeff[at]=c;at+=1
        offsets[k+1]=at
    data=dict(zip(ARRAYS,(pivot,offsets,cols,coeff,labels)))
    assert at==count
    return data,context,digest(data,context)


def write_npz(file,ech,labels,rows_sha,p=1009,pole_n=17):
    data,c,h=pack(ech,labels,rows_sha,p,pole_n)
    np.savez(file,**data,context_utf8=np.frombuffer(enc(c),dtype="u1"),
             payload_sha256=np.frombuffer(h.encode("ascii"),dtype="u1"))
    return c,h


def save_tmp(path,ech,labels,rows_sha,p=1009,pole_n=17):
    """Write one atomic explicitly requested archive under /tmp."""
    here=Path(path).resolve()
    assert here.suffix==".npz" and here.is_relative_to(Path("/tmp"))
    f=tempfile.NamedTemporaryFile(dir=here.parent,prefix=here.name+".",delete=False)
    try:
        with f:
            info=write_npz(f,ech,labels,rows_sha,p,pole_n)
            f.flush();os.fsync(f.fileno())
        os.replace(f.name,here)
    except BaseException:
        Path(f.name).unlink(missing_ok=True)
        raise
    return info


def read_npz(file,*,expected_label_sha=None,expected_rows_sha=None,expected_p=None,expected_pole_n=None):
    with np.load(file,allow_pickle=False) as A:
        assert set(A.files)==set(ARRAYS)|{"context_utf8","payload_sha256"}
        assert A["context_utf8"].dtype==np.dtype("u1")
        assert A["payload_sha256"].dtype==np.dtype("u1")
        c=json.loads(A["context_utf8"].tobytes())
        data={k:A[k] for k in ARRAYS}
        h=A["payload_sha256"].tobytes().decode("ascii")
    assert all(data[k].dtype==t for k,t in zip(ARRAYS,TYPES))
    assert c["schema"]==SCHEMA and h==digest(data,c)
    n,p,pole_n=c["n"],c["p"],c["pole_n"]
    assert isinstance(n,int) and isinstance(p,int) and isinstance(pole_n,int)
    assert 2<p<32768 and all(p%d for d in range(2,int(p**0.5)+1))
    for name,expected in (("label_sha256",expected_label_sha),("rows_sha256",expected_rows_sha),
                          ("p",expected_p),("pole_n",expected_pole_n)):
        assert expected is None or c[name]==expected,(name,c[name],expected)
    labels=data["orbit_labels"]
    assert labels.shape==(n,10) and label_hash(labels,pole_n//2)==c["label_sha256"]
    pv,off,ci,co=(data[k] for k in ARRAYS[:4])
    assert len(pv)==c["pivot_count"] and len(set(map(int,pv)))==len(pv)
    assert all(0<=int(j)<n for j in pv)
    assert off.shape==(len(pv)+1,) and off[0]==0 and off[-1]==len(ci)==len(co)
    assert all(a<=b for a,b in zip(off,off[1:]))
    seen=set();ech=[]
    for k,j in enumerate(map(int,pv)):
        seen.add(j)
        I=ci[off[k]:off[k+1]];C=co[off[k]:off[k+1]]
        assert all(int(x)<int(y) for x,y in zip(I,I[1:]))
        R={}
        for i,v in zip(map(int,I),map(int,C)):
            assert 0<=i<n and i not in seen and 0<v<p
            R[i]=v
        ech.append((j,R))
    return ech,labels,c,h


if __name__=="__main__":
    z=[(1,1,1,1,1,2,2,2,2,2),(1,1,1,2,1,2,1,2,2,2),
       (1,1,1,2,1,2,2,2,2,1),(1,1,1,2,2,2,1,2,1,2)]
    E=[(0,{2:3,3:1006}),(2,{1:5})]
    h=rows_hash([((0,1),(2,3),(3,-3)),((1,5),(2,1))])
    f=io.BytesIO();c,d=write_npz(f,E,z,h,pole_n=5)
    f.seek(0);EE,labels,info,dd=read_npz(f,expected_label_sha=c["label_sha256"],
                                        expected_rows_sha=h,expected_p=1009,expected_pole_n=5)
    assert E==EE and z==list(map(tuple,labels)) and c==info and d==dd
    f.seek(0)
    try:
        read_npz(f,expected_rows_sha="0"*64)
    except AssertionError:pass
    else:raise AssertionError("archive with wrong context did not reject")
    print("exact in-memory NPZ roundtrip, no pickle; context mismatch rejected")
    print("fixture payload SHA256",d)

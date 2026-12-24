"""Streaming exact residue at x=7 for a certified reflection-odd W5 cubic.

Reads source-tagged .npz bytes and emits a JSON witness on stdout. No physical
mode evaluator, exact polar reconstruction, temporary arrays on disk, or
side effects. A chunk stores only that many state/coefficients in memory.
"""
import argparse
from fractions import Fraction as F
from hashlib import file_digest
from io import BytesIO
import json
from math import comb,factorial,lcm,prod
from pathlib import Path
from zipfile import ZipFile
import numpy as np

TAGS={
 "d":"cubic-S-plus-tA-source-20261221",
 "o":"cubic-S-plus-tA-orthogonal-1-minus1-source-20261221",
 "u":"cubic-S-plus-tA-reflection-odd-u-outer-source-20261221",
 "v":"cubic-S-plus-tA-reflection-odd-v-inner-source-20261221",
}
S0=480*prod(range(1,16,2))**5
D0=S0*2**14*factorial(14)
POWERS={0:2}|{z*z:3 if z%2 else 5 for z in range(1,15)}
PRE=-F(7*comb(28,14),230400*4**14)

def header(file):
    version=np.lib.format.read_magic(file)
    if version==(1,0):return np.lib.format.read_array_header_1_0(file)
    if version==(2,0):return np.lib.format.read_array_header_2_0(file)
    raise ValueError(f"unsupported .npy array-header version {version!r}")

def read_exact(file,n):
    b=file.read(n)
    if len(b)!=n:raise ValueError("truncated NPZ tensor")
    return b

def npz_rows(z,tag,chunk):
    if set(z.namelist())!={"states.npy","coef.npy","source_tag.npy"}:
        raise ValueError("unexpected NPZ archive members")
    if len(z.namelist())!=3 or z.getinfo("source_tag.npy").file_size>512:
        raise ValueError("unexpected NPZ tag member")
    with BytesIO(z.read("source_tag.npy")) as h:
        lab=np.load(h,allow_pickle=False)
    if lab.ndim or str(lab)!=tag:raise ValueError("source tag mismatch")
    with z.open("states.npy") as a,z.open("coef.npy") as b:
        ss,sf,sd=header(a);cs,cf,cd=header(b)
        if (len(ss)!=2 or ss[1]!=10 or cs!=(ss[0],) or ss[0]<=0 or
                sf or cf or sd!=np.dtype("uint8") or cd!=np.dtype("<i8")):
            raise ValueError("unexpected immutable archive tensor layout")
        for lo in range(0,ss[0],chunk):
            m=min(ss[0]-lo,chunk)
            st=np.frombuffer(read_exact(a,10*m),dtype=sd).reshape(m,10)
            co=np.frombuffer(read_exact(b,8*m),dtype=cd)
            if np.any(co==0):raise ValueError("unexpected zero state coefficient")
            yield st,co
        if a.read(1) or b.read(1):raise ValueError("trailing bytes in NPZ tensor")

def regular(k,c):
    u=[c-k+2*j for j in range(k+1) if c-k+2*j]
    v=[c+k-2*j-14 for j in range(k+1) if c+k-2*j-14]
    return F(1,prod(u+v))

def table():
    m=np.empty((8,29),dtype=object);m.fill(F(0));scale=1
    for k in range(8):
        for c in range(-14+k,15-k):
            w=regular(k,c);m[k,c+14]=w;scale=lcm(scale,w.denominator)
    for i in np.ndindex(m.shape):m[i]=int(m[i]*scale)
    return m,scale

def transport(st,co):
    da=st[:,0].astype(np.int64);a=st[:,1:5].astype(np.int64)
    k=st[:,5:10].astype(np.int64)-1
    if (np.any(da<1) or np.any(da>15) or np.any(da%2!=1) or
          np.any((a<1)|(a>8)) or np.any((k<0)|(k>7))):
        raise ValueError("archive state exponent outside supported range")
    AX=np.array([factorial((17-i)//2-1) if i%2 and i<17 else 0 for i in range(18)],dtype=object)
    SP=np.array([prod(range(1,2*(8-i),2)) for i in range(9)],dtype=object)
    RI=np.array([factorial(i) for i in range(8)],dtype=object)
    K=np.sum(k,axis=1);shift=np.sum(a,axis=1)+2*K-22
    if np.any((shift<0)|(shift>=63)):raise ValueError("archive shift outside int64 bound")
    W=co.astype(object)*16*AX[da]*np.left_shift(1,shift).astype(object)*(1-2*((K+5)%2))
    for i in range(4):W*=SP[a[:,i]]
    for j in range(5):W*=RI[k[:,j]]
    ga=2*a-15+k[:,:4]+k[:,1:]
    d=np.column_stack([np.cumsum(ga[:,::-1],axis=1)[:,::-1],np.zeros(len(st),dtype=np.int64)])
    return k,d,W

def exact_sum(rows):
    T,L=table()
    total=states=hits=0
    ts=np.arange(-14,15,dtype=np.int16)
    for st,co in rows:
        states+=len(st)
        ks=st[:,5:10].astype(np.int16)-1
        a=st[:,1:5].astype(np.int16)
        ga=2*a-15+ks[:,:4]+ks[:,1:]
        d=np.column_stack([np.cumsum(ga[:,::-1],axis=1,dtype=np.int16)[:,::-1],np.zeros(len(st),dtype=np.int16)])
        c=ts[None,:,None]-d[:,None,:]
        r=c-14
        p=np.sum((np.abs(c)<=ks[:,None,:])&(((c+ks[:,None,:])&1)==0),axis=2,dtype=np.uint8)
        q=np.sum((np.abs(r)<=ks[:,None,:])&(((r+ks[:,None,:])&1)==0),axis=2,dtype=np.uint8)
        rows_idx,ti=np.nonzero((p>0)&(q>0))
        if np.any(p[rows_idx,ti]!=1) or np.any(q[rows_idx,ti]!=1):
            raise ValueError("archive violates simple-endpoint support theorem")
        if not len(rows_idx):continue
        k,direct,W=transport(st[rows_idx],co[rows_idx])
        if not np.array_equal(direct,d[rows_idx]):
            raise ValueError("rail transport mismatch")
        cc=ts[ti,None]-direct
        if np.any(np.abs(cc)>14-k):
            raise ValueError("invalid regular denominator table index")
        total+=sum(W*np.prod(T[k,cc+14],axis=1))
        hits+=len(rows_idx)
    residue=PRE*F(total,L**5)
    Drest=prod((196-r)**m for r,m in POWERS.items() if r!=196)
    top=residue*56*D0*Drest
    if top.denominator!=1:raise ValueError("endpoint numerator coefficient not integral")
    return {"states":states,"simple_collisions":hits,"x_residue_at_7":str(residue),
       "P_coefficient_(y-196)^4":str(top.numerator),"Y":196}

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("axis",choices=tuple(TAGS))
    p.add_argument("archive",type=Path)
    p.add_argument("--sha256",required=True)
    p.add_argument("--chunk",type=int,default=8192)
    a=p.parse_args()
    if not 1<=a.chunk<=32768:p.error("chunk must be in 1..32768")
    with a.archive.open("rb") as h:
        sha=file_digest(h,"sha256").hexdigest()
        if sha!=a.sha256:raise ValueError("archive SHA-256 mismatch")
        h.seek(0)
        with ZipFile(h) as z:
            result=exact_sum(npz_rows(z,TAGS[a.axis],a.chunk))
    print(json.dumps({"source_tag":TAGS[a.axis],"state_sha256":sha,
          "quantity":"independent_simple_endpoint_x7",**result},sort_keys=True))

if __name__=="__main__":main()


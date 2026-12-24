
"""Tagged lower-pole shifts and reproducible exact signed row compression.

The projected rows are equations in the rational quotient by known channels.
This module never factors a large matrix. Its CLI only runs a q5->q7 fixture.
"""
from collections import Counter
from fractions import Fraction as F
from hashlib import sha256
from typing import NamedTuple
import json

import numpy as np
from scipy.sparse import csr_matrix

import k5_q7 as base
from k5_q15_geometry import orbit,converges,enumeration


class Row(NamedTuple):
    kind: str                 # "P" position residual or "S" cotree shift
    source: str               # sorted residual-row index or canonical lower label
    mark: int                # -1 unmarked; -2 for P; otherwise zero-based edge index
    factor: F                # physical RHS factor for shift; 0 for quotient P
    full_terms: int          # number before filtering for S; -1 for quotient P
    terms: tuple             # canonical residual (column, integer coefficient)


def lex(a):
    return "".join(map(str,a))


COT=tuple(tuple(sorted(C)) for C in base.COTREES)
assert len(COT)==125 and len(set(COT))==125
COT_N=tuple(sum(i in C for C in COT) for i in range(10))
assert COT_N==(75,)*10


def lower_shifts(where,ix,lower_n=15,sources=None):
    """Yield all unmarked/marked rows, including zero residual rows.

    where maps each canonical upper tuple to its pre-peel domain index; ix
    maps the unclosed domain indices to residual columns. A dropped upper
    term is known to vanish in the quotient. Canonical duplicates are
    accumulated as MULTIPLICITIES, never deduplicated.
    """
    assert lower_n>=5 and lower_n%2
    if sources is None:sources=sorted(enumeration(lower_n))
    prev=None
    for a in sources:
        a=tuple(a)
        assert (prev is None or prev<a) and converges(a,lower_n)
        prev=a
        counts=[Counter() for _ in range(11)]
        for C in COT:
            b=orbit(tuple(x+(i in C) for i,x in enumerate(a)))
            j=ix.get(where[b])
            if j is None:continue
            counts[0][j]+=1
            for m in C:counts[m+1][j]+=1
        ident=lex(a)
        for k,C in enumerate(counts):
            m=k-1
            factor=F(1) if m==-1 else F(2*a[m],lower_n)
            full=125 if m==-1 else 75
            assert sum(C.values())<=full
            yield Row("S",ident,m,factor,full,tuple(sorted(C.items())))


def position_rows(projected):
    """Exact stored projected position rows, with stable local numbering.

    Their earlier row gcd normalizations are already part of the row data.
    The proof only uses homogeneous quotient equations and does not require
    reconstructing a discarded exact RHS scale for P rows.
    """
    for i,R in enumerate(projected):
        yield Row("P",str(i),-2,F(0),-1,tuple(R))


def key(row):
    return f"{row.kind}|{row.source}|{row.mark}"


def encode(row):
    tl=",".join(f"{j}:{c}" for j,c in row.terms)
    return (f"{key(row)}|{row.factor.numerator}/{row.factor.denominator}|"
            f"{row.full_terms}|{tl}\n").encode("ascii")


def bucket_of(row,seed,buckets):
    # The bucket assignment uses the stable source tag, not Python hash(),
    # canonical-width changes, process order, empty rows or omitted peers.
    h=sha256(f"tagged-v1|{seed}|{key(row)}".encode("ascii")).digest()
    return int.from_bytes(h[:8],"little")%buckets, (1 if h[8]&1 else -1)


def materialize(rows,seed,buckets,selected):
    """Yield a JSON-serializable piece for each source row in chosen buckets."""
    selected=set(selected)
    for row in rows:
        b,sgn=bucket_of(row,seed,buckets)
        if b not in selected:continue
        yield {"bucket":b, "sign":sgn, "tag":key(row),
               "rhs_factor":[row.factor.numerator,row.factor.denominator],
               "full_terms":row.full_terms, "row_terms":row.terms}


def sketch(rows,n,buckets,p=1009,seed=173):
    """Return a compact CSR sketch and exact reproducibility metadata.

    Static rectangular bucket storage is int16, not a dense giant solve.
    At q17 with 1320 buckets, its shape is 1320x52411 (~132 MiB).
    """
    assert n>=1 and buckets>=1 and 2<p<32768
    # Store reduced slots in int16; Python integers perform every signed update.
    M=np.zeros((buckets,n),dtype="<i2")
    trace=sha256()
    counts=Counter()
    for row in rows:
        trace.update(encode(row))
        counts[row.kind]+=1
        counts["empty"]+=int(not row.terms)
        b,sgn=bucket_of(row,seed,buckets)
        for j,c in row.terms:
            assert 0<=j<n
            M[b,j]=(int(M[b,j])+sgn*int(c))%p
    dd=sha256(memoryview(M).cast("B")).hexdigest()
    # Keep CSR in int16 until the projection helper converts it to int64.
    R=csr_matrix(M)
    return R,{"algorithm":"tagged-v1","seed":seed,"buckets":buckets,
              "columns":n,"prime":p,"stream_sha256":trace.hexdigest(),
              "sketch_dense_i16_le_sha256":dd,"counts":dict(counts)}


def fixture():
    from contextlib import redirect_stdout
    from io import StringIO
    LO=tuple(tuple(map(int,s)) for s in
             ("1111122222","1112121222","1112122221","1112221212","1122212211"))
    LR=((F(-5,3),F(7,36)),(F(-1,6),F(1,24)),(F(1),-F(1,12)),
        (F(2,3),-F(1,18)),(-F(8,3),F(5,18)))
    lo=dict(zip(LO,LR))
    with redirect_stdout(StringIO()): upper,UR=base.main()
    where={a:i for i,a in enumerate(upper)}
    ix={i:i for i in range(len(upper))}
    allrows=list(lower_shifts(where,ix,5,sources=sorted(LO)))
    assert len(allrows)==55 and max(c for row in allrows for j,c in row.terms)>1
    weighted=max(allrows,key=lambda row:max(c for j,c in row.terms))
    print("weighted canonical example",key(weighted),"distinct columns",len(weighted.terms),
          "physical cotree count",weighted.full_terms,"max integer coefficient",max(c for j,c in weighted.terms))
    for row in allrows:
        a=tuple(map(int,row.source))
        assert sum(c for j,c in row.terms)==row.full_terms
        assert tuple(sum(c*UR[j][z] for j,c in row.terms) for z in (0,1))==tuple(
            row.factor*x for x in lo[a])
        # Independently count a forbidden set-based loss of widths.
        C=[T for T in COT if row.mark==-1 or row.mark in T]
        naive=Counter(where[orbit(tuple(x+(i in T) for i,x in enumerate(a)))] for T in C)
        assert dict(row.terms)==dict(naive)

    # Drop every 4th input and reindex, replaying the exact original factors.
    i2={j:t for t,j in enumerate(i for i in range(len(upper)) if i%4)}
    sub=list(lower_shifts(where,i2,5,sources=sorted(LO)))
    for a,b in zip(allrows,sub):
        assert a[:5]==b[:5]
        assert tuple(sorted((i2[j],c) for j,c in a.terms if j in i2))==b.terms
    extra=list(position_rows([((0,2),(1,-4)),((0,-3),(3,2))]))
    R,meta=sketch(iter(extra+sub),len(i2),19,p=1009,seed=177)
    M=R.toarray()
    K=np.zeros_like(M)
    pieces=list(materialize(iter(extra+sub),177,19,range(19)))
    assert len(pieces)==57 and meta["counts"]["S"]==55 and meta["counts"]["P"]==2
    for item in pieces:
        for j,c in item["row_terms"]:
            k=item["bucket"];K[k,j]=(int(K[k,j])+item["sign"]*c)%1009
    assert np.array_equal(M,K)
    assert sha256(K.astype("<i2",copy=False).tobytes(order="C")).hexdigest()==meta["sketch_dense_i16_le_sha256"]
    assert sketch(iter(extra+sub),len(i2),19,p=1009,seed=177)[1]==meta
    print("all 55 exact q5->q7 shifts match both rational channels with canonical multiplicities intact")
    print("masked reindexing and row materialization agree exactly with independent signed accumulation")
    print("fixture metadata",json.dumps(meta,sort_keys=True))


if __name__=="__main__":fixture()

"""K5 with nine subdivisions. Complete labelled census and exact rank witnesses."""
import ctypes
from fractions import Fraction as Q
from hashlib import sha256
from itertools import combinations,permutations,product
import json
from math import comb, factorial, prod
from pathlib import Path
import random
import subprocess
import sys
import tempfile

from flint import nmod_mat, fmpz_mat
import numpy as np

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parents[1]/"six-loop-source-polynomials"))
from weights import EDGES,CHANNELS,shape_plan
from first_currents import Periods
from htk.graph import Graph
P=1000003


def census():
    triples=[[i for i,(u,v) in enumerate(EDGES) if u in S and v in S]
             for k in (3,4) for S in combinations(range(5),k)]
    permutations_E=[tuple(EDGES.index(tuple(sorted((p[u],p[v])))) for u,v in EDGES)
                    for p in permutations(range(5))]
    def valid(lengths,H):
        return all(sum(lengths[i] for i in F)>H*(1 if len(F)==3 else 3) for F in triples)
    trees=[t for t in combinations(range(10),4) if all(len(set(F)&set(t))<=(2 if len(F)==3 else 3) for F in triples)]
    assert len(trees)==125
    seen=set()
    out=[]
    for L in product((1,2,3),repeat=10):
        if sum(L)!=19 or L in seen or not valid(L,3):
            continue
        orbit={tuple(L[i] for i in p) for p in permutations_E}
        seen.update(orbit)
        count=0
        for T in trees:
            parent=[L[i]-int(i not in T) for i in range(10)]
            if min(parent)>0 and max(parent)<=2 and valid(parent,2):
                count+=1
        out.append(dict(lengths=L,orbit=len(orbit),parents=count))
    assert len(seen)==4680 and len(out)==54
    return out


def graph(L):
    edges=[]
    n=5
    for k,(i,j) in zip(L,EDGES):
        path=[i]+list(range(n,n+k-1))+[j]
        n+=k-1
        edges.extend(zip(path,path[1:]))
    return Graph(n,edges)


def cycles(L):
    C=graph(L).cycle_matrix()
    starts=np.cumsum([0]+list(L[:-1]))
    for row in C:
        for i,k in zip(starts,L):
            assert len(set(row[i:i+k]))==1
    return np.array(C,dtype=np.int64)[:,starts]


def assignment(seed):
    # Nine bivalent charges, then four independent branch directions.
    gen=random.Random(840763+seed)
    if seed<0:
        return [[int(j==9)-int(j==10),gen.randint(1,131),gen.randint(1,131)] for j in range(13)]
    return [[gen.choice((-7,-5,-3,-2,-1,1,2,3,5,7)) for _ in range(3)] for j in range(13)]


def blocks(L,seed):
    C=cycles(L)
    src=assignment(seed)
    fixed=np.repeat(np.arange(10),np.array(L)-1)
    F=np.array([np.kron(v,C[:,j]) for v,j in zip(src,fixed)],dtype=np.int64).T
    rref,r=nmod_mat(F.T.tolist(),P).rref()
    if r<9:
        return None
    pivots=[next(i for i,x in enumerate(row) if x) for row in rref.tolist()]
    rest=[j for j in range(18) if j not in pivots]
    M=nmod_mat(F[pivots].tolist(),P)
    left=nmod_mat(F[rest].tolist(),P)*M.inv()
    test=np.zeros((9,18),dtype=np.int64)
    test[:,rest]=np.eye(9,dtype=np.int64)
    test[:,pivots]=-np.array([[int(x) for x in row] for row in left.tolist()])
    assert not np.any(test@F%P)
    # Eliminate the occupied rows in the determinant.
    coeff=np.einsum("ijk,ke,sj->eis",test.reshape(9,3,6),C[:,1:],np.asarray(src[9:],dtype=np.int64))
    sign=(-1)**(sum(pivots)-36+sum(i*(k-1) for i,k in enumerate(L)))
    # The omitted averaged column lies at position 0. Each fixed column
    # before averaging passes i previous averaged columns after deletion.
    value=Q(sign*int(M.det()),prod(factorial(k-1) for k in L))
    return np.ascontiguousarray(coeff%P,dtype=np.uint32),value.numerator*pow(value.denominator,-1,P)%P


def prepare_lines(ls):
    pos=np.zeros(ls.K,dtype=np.int32)
    pos[ls.cube]=np.arange(ls.M,dtype=np.int32)
    sets=[]
    for axis,stride in enumerate(ls.stride):
        lengths=np.zeros(ls.M,dtype=np.int8)
        np.add.at(lengths,pos[ls.cube-ls.dig[:,axis].astype(np.int64)*stride],1)
        for k in range(2,7):
            starts=ls.cube[lengths==k]
            line=np.empty((len(starts),k+1),dtype=np.uint32)
            line[:,0]=k
            line[:,1:]=pos[starts[:,None]+stride*np.arange(k)]
            sets.append(line.ravel())
    return np.concatenate(sets)


def tt():
    table=np.zeros((2,6,6),dtype=np.int64)
    for i in range(6):
        for j in range(i+1):
            table[0,i,j]=((-1)**(i-j)*comb(i,j)*pow(factorial(i),-1,P))%P
        table[1,0,0]=1
        if i:
            table[1,:,i]=-i*table[1,:,i-1]
            table[1,1:,i]+=table[1,:5,i-1]
    return np.ascontiguousarray(table%P,dtype=np.uint32)


def lib():
    with tempfile.TemporaryDirectory() as home:
        target=Path(home)/"rank.so"
        subprocess.run(["c++","-O3","-fPIC","-std=c++17","-shared",str(HERE/"rank.cpp"),"-o",str(target)],check=True)
        dll=ctypes.CDLL(str(target))
    i=ctypes.c_int
    u=ctypes.c_uint
    arr=np.ctypeslib.ndpointer(dtype=np.uint32,flags="C_CONTIGUOUS")
    digits=np.ctypeslib.ndpointer(dtype=np.int8,flags="C_CONTIGUOUS")
    dll.prepare.argtypes=[i,digits,arr]
    dll.values.argtypes=[i,arr,arr,u,arr]
    dll.transform.argtypes=[i,arr,arr,arr]
    for f in (dll.prepare,dll.values,dll.transform):
        f.restype=None
    return dll


def sources(seed):
    rows=assignment(seed)
    slots=rows[9:]+[[P*x for x in row] for row in rows[:9]]
    slots.insert(4,[-sum(row) for row in zip(*slots)])
    assert all(sum(row)==0 for row in zip(*slots))
    if seed<0:
        assert [r[0] for r in slots]==[1,-1]+[0]*12
        assert all(u[1]*v[2]!=u[2]*v[1] for u,v in combinations(slots[5:],2))
    else:
        assert all(0 not in row for row in slots)
        assert all(fmpz_mat(list(three)).det() for three in combinations(slots,3))
    return slots


def main(indices,dipole=False):
    cases=census()
    plan=shape_plan((0,4,7))
    assert plan.core_edges==EDGES and plan.gauge==0
    assert all(P%d for d in range(2,1001)) and plan.grid_laplacian_bound<P
    table=Periods()
    periods=np.asarray((table.integers%P).tolist(),dtype=np.int64)
    periods=periods*np.array([pow(d,-1,P) for d in table.scales],dtype=np.int64)%P
    ls=plan.lower_set
    ex=plan.exponents()
    mask=plan.support_mask(ex)
    ex=ex[mask].astype(np.int32)
    lines=prepare_lines(ls)
    T=tt()
    dll=lib()
    H=np.empty((ls.M,37),dtype=np.uint32)
    dll.prepare(ls.M,ls.dig,H)
    S=np.empty(ls.M,dtype=np.uint32)
    assert ls.M==683834 and len(ex)==518124
    seeds=(-1,-2,-3) if dipole else (3,20,21)
    result=dict(prime=P,period_sha256=table.digest,channels=CHANNELS,
                ordered_lengths=len(cases),labelled=sum(c["orbit"] for c in cases),
                no_cotree_parent=[i for i,c in enumerate(cases) if not c["parents"]],
                source_matrices=[sources(seed) for seed in seeds],nodes=ls.M,
                supported=len(ex),cases=[])
    for idx in indices:
        case=cases[idx]
        L=case["lengths"]
        assert L[0]==1
        powers=5+np.asarray(L,dtype=np.int32)-ex
        assert powers.min()>0 and powers.max()<9
        vectors=periods[table.shifted(table.halves(powers),())]
        found=[]
        sizes=[]
        digest=sha256()
        for seed in seeds:
            coeff,factor=blocks(L,seed)
            dll.values(ls.M,H,coeff,factor,S)
            dll.transform(len(lines),lines,T,S)
            assert not np.any(S[~mask])
            reduced=S[mask]
            digest.update(reduced.astype("<u4").tobytes())
            sizes.append(int(np.count_nonzero(reduced)))
            found.append(((reduced.astype(np.int64)@vectors)%P).tolist())
        rank_det=int(nmod_mat(found,P).det())
        print(idx,rank_det,found,file=sys.stderr,flush=True)
        result["cases"].append(dict(index=idx,**case,coefficients_mod_p=found,
                                    polynomial_nonzero_counts=sizes,
                                    determinant=rank_det,sha256=digest.hexdigest()))
    assert all(row["determinant"] for row in result["cases"])
    return result


if __name__=="__main__":
    args=sys.argv[1:]
    dipole="--dipole" in args
    print(json.dumps(main([int(i) for i in args if i!="--dipole"] or range(54),dipole),indent=2))

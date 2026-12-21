#!/usr/bin/env python3
"""Independent q19/2 deep-table cut and position-equation checker."""
from argparse import ArgumentParser
from fractions import Fraction
from hashlib import sha256
from itertools import combinations,permutations
from math import lcm
from operator import itemgetter
from pathlib import Path
import json
import numpy as np

N=19
M=9
edges=tuple(combinations(range(5),2))
pos={a:i for i,a in enumerate(edges)}
incident=tuple(tuple(i for i,e in enumerate(edges) if v in e) for v in range(5))
perms=tuple(itemgetter(*(pos[tuple(sorted((p[v],p[w])))] for v,w in edges))
            for p in permutations(range(5)))
def orbit(a):return min(p(a) for p in perms)
def pair(v,w):return pos[tuple(sorted((v,w)))]
def deficits(a):return tuple(sum(a[i] for i in I)-N for I in incident)
def depth(a):return -min(deficits(a))
def cut_matrix():
    columns=[];bounds=[]
    for mask in range(1,1023):
        parent=list(range(5))
        def root(v):
            while v!=parent[v]:v=parent[v]
            return v
        rank=0;column=[]
        for i,(u,v) in enumerate(edges):
            included=(mask>>i)&1
            column.append(2*included)
            if included:
                r,s=root(u),root(v)
                if r!=s:parent[r]=s;rank+=1
        columns.append(column)
        bounds.append(N*(mask.bit_count()-rank))
    return np.asarray(columns,dtype=np.int16).T,np.asarray(bounds,dtype=np.int16)

def parse(path,expected,d,test_cuts):
    count,digest=expected
    H=sha256();T={};prev=None;batch=[];mincut=1000
    if test_cuts:rows,bounds=cut_matrix()
    def arctan(z):
        t=sum((Fraction((-1)**j,(2*j+1)*z**(2*j+1)) for j in range(24)),Fraction(0))
        return t,t+Fraction(1,49*z**49)
    a,b=arctan(5);c,e=arctan(239);P=(16*a-4*e,16*b-4*c)
    with open(path,"rb") as f:
        for line in f:
            H.update(line)
            name,a,b=line.decode("ascii").split("\t")
            v=tuple(map(int,name));x,y=Fraction(a),Fraction(b)
            assert prev is None or prev<v
            assert len(v)==10 and min(v)>=1 and max(v)<=M and sum(v)==57
            assert depth(v)==d and orbit(v)==v
            assert min(x+p*p*y for p in P)>0
            assert line==f"{name}\t{x}\t{y}\n".encode()
            T[v]=(x,y);prev=v
            if test_cuts:
                batch.append(v)
                if len(batch)==384:
                    mincut=min(mincut,int((np.asarray(batch,dtype=np.int16)@rows-bounds).min()))
                    batch.clear()
    if batch:mincut=min(mincut,int((np.asarray(batch,dtype=np.int16)@rows-bounds).min()))
    assert len(T)==count and H.hexdigest()==digest
    if test_cuts:assert mincut>=1
    print("INDEPENDENT_DEEP_TIER",d,len(T),H.hexdigest(),"proper-cut margin",mincut if test_cuts else "not rerun",flush=True)
    return T
def transfer(a,loss,gain):
    b=list(a);b[loss]-=1;b[gain]+=1;return orbit(b)
def position_row(a,d,v,w):
    if v==w or d[w]>=M or max(a[j] for j in incident[w])>=M:return None
    rem=tuple(x for x in range(5) if x not in (v,w))
    if any(sum(a[pair(x,y)] for x,y in combinations((v,*J),2))<M+2
           for J in combinations(rem,2)):return None
    source=tuple(pair(v,i) for i in rem)
    if min(a[j] for j in source)<2:return None
    center=pair(v,w)
    S=[(a,-3*N+4*a[center]+2*sum(a[r] for r in source))]
    for r,i in zip(source,rem):
        for t,sgn in ((center,-1),(pair(w,i),1)):
            S.append((transfer(a,r,t),sgn*(N-2*a[t]-2)))
    return S
def scaled(T):
    D5=D7=1
    for a,b in T.values():D5=lcm(D5,a.denominator);D7=lcm(D7,b.denominator)
    return {a:(B.numerator*(D5//B.denominator),C.numerator*(D7//C.denominator))
            for a,(B,C) in T.items()}
def check_rows(T,depths,sample,all_rows):
    T=scaled(T)
    ct=0
    for k,U in sorted(depths.items()):
        U=tuple(U)
        per_depth=0
        if k>=8 or all_rows or len(U)<=sample:
            indices=range(len(U))
        else:
            indices=sorted({j*(len(U)-1)//(sample-1) for j in range(sample)})
        for ix in indices:
            a=U[ix];d=deficits(a);found=False
            for v in range(5):
                for w in range(5):
                    # In the deepest tier a single verified strict downward row
                    # per center is sufficient, unless --all-rows is specified.
                    if k>=8 and not all_rows and (found or d[w]!=-k):continue
                    S=position_row(a,d,v,w)
                    if S is None:continue
                    assert all(b in T for b,c in S),(k,a,v,w)
                    if k>=8 and not all_rows:
                        if not all(depth(b)==k-1 for b,c in S[1:]):continue
                    u=z=0
                    for b,c in S:
                        A,B=T[b];u+=c*A;z+=c*B
                    assert u==z==0,(k,a,v,w,u,z)
                    found=True;per_depth+=1
            if k>=8 and not all_rows:assert found,(k,a)
        ct+=per_depth
        print("INDEPENDENT_ORIGINAL_ROWS",k,len(indices),per_depth,flush=True)
    return ct
def main():
    p=ArgumentParser(description=__doc__)
    p.add_argument("manifest",type=Path)
    p.add_argument("deep_dir",type=Path)
    p.add_argument("depth2",type=Path)
    p.add_argument("--audit-per-tier",type=int,default=256)
    p.add_argument("--all-rows",action="store_true")
    a=p.parse_args()
    assert a.audit_per_tier>=2
    expected={k:(int(n),H) for k,n,H in
              (line.split("\t") for line in a.manifest.read_text().splitlines()[1:])}
    T=parse(a.depth2,expected["2"],2,False)
    depths={}
    for k in range(3,16):
        U=parse(a.deep_dir/f"depth{k}.tsv",expected[str(k)],k,True)
        assert T.keys().isdisjoint(U)
        depths[k]=tuple(U);T.update(U)
    assert sum(map(len,depths.values()))==124348 and len(T)==201765
    ct=check_rows(T,depths,a.audit_per_tier,a.all_rows)
    print("INDEPENDENT_DEEP_CHECK_COMPLETE",sum(map(len,depths.values())),1022,ct,flush=True)
if __name__=="__main__":main()

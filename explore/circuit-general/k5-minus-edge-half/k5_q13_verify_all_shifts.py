"""Cold independent spanning-tree sum replay for complete q13 and q11 tables."""
import argparse
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from hashlib import sha256
from itertools import combinations
from pathlib import Path

import k5_q7 as base

Q = F(11, 2)

def read_table(p, lower=False):
    raw = p.read_bytes()
    h = sha256(raw if lower else raw.split(b'\n',1)[1]).hexdigest()
    assert h == ("c1374e033e27ff2e6d49e8f94f2791fdbcf83b970dc57e18cb02cad7c48fd53d" if lower else
                 "e9e3b7b791f37d5ff3b2a4a4a5d581faca6ef25c88bf5097718316c88dca7067")
    table = {}
    for row in raw.decode().splitlines()[1:]:
        f = row.split("\t")
        t, a, b = f[0], f[-2], f[-1]
        table[tuple(map(int,t))] = (F(a), F(b))
    assert len(table) == (3947 if lower else 17979)
    return table

def spanning_cotrees():
    edges = tuple(combinations(range(5),2))
    for T in combinations(range(10),4):
        root = list(range(5))
        def find(x):
            while root[x] != x:
                x = root[x]
            return x
        for i in T:
            b,c = edges[i]
            x,y = find(b),find(c)
            if x == y:
                break
            root[x] = y
        else:
            yield tuple(i for i in range(10) if i not in T)

def check(low, up):
    cotrees = tuple(spanning_cotrees())
    assert len(cotrees) == 125
    masks = [tuple(int(i in C) for i in range(10)) for C in cotrees]
    @lru_cache(maxsize=65536)
    def canon(a):
        return base.orbit(a)
    n = 0
    for a, val in low.items():
        all_terms=Counter()
        marked=[Counter() for _ in range(10)]
        for C,b in zip(cotrees,masks):
            key=canon(tuple(x+y for x,y in zip(a,b)))
            all_terms[key]+=1
            for i in C:
                marked[i][key]+=1
        def ev(row):
            return tuple(sum((w*up[x][k] for x,w in row.items()),F(0)) for k in range(2))
        assert ev(all_terms) == val, a
        for i,row in enumerate(marked):
            assert ev(row) == tuple(F(a[i],1)*x/Q for x in val), (a,i)
        n+=11
        if n%5500==0:
            print("validated",n,"equations",flush=True)
    assert n==43417
    print(n,"exact lower-pole equations passed (including direct-only rows)",flush=True)

if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("lower",type=Path)
    p.add_argument("upper",type=Path)
    args=p.parse_args()
    check(read_table(args.lower,True), read_table(args.upper))

"""Finite induction base and independent ranks of restricted trace maps."""
from itertools import combinations_with_replacement as pairs
from math import comb
from pathlib import Path
from random import Random
import sys
import json

import numpy as np
from flint import fmpq_mat, nmod_mat
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from fusion_fiber import Fiber, fixture, modular_rank, PRIME


def build(n):
    d = n-6
    m = n-1
    rng = Random(100*n)
    Z = [[rng.randrange(-5,6) for j in range(d)] for i in range(m)]
    unit = range(d)
    mon = list(pairs(unit,2))
    sq = [ [row[a]*row[b] for a,b in mon] for row in Z]
    assert fmpq_mat(sq).rank() == m
    assert fmpq_mat([[1]+row for row in Z]).rank() == d+1
    for i in range(m):
        # Test independence of the remaining squares modulo the multiples of z_i.
        others = sq[:i]+sq[i+1:]
        add = [[(a==c)*Z[i][b]+(b==c)*Z[i][a] for a,b in mon] for c in unit]
        assert fmpq_mat(others+add).rank() == d+m-1

    q = {t:i for i,t in enumerate(mon)}
    cub = list(pairs(unit,3))
    sy = list(pairs(range(len(mon)),2))
    rows = {ab:i for i,ab in enumerate(sy)}
    def order(*a):
        return tuple(sorted(a))

    columns = [(i,a,b) for i in range(m) for a,b in mon]
    mat = [[0]*len(columns) for _ in range(len(sy)+len(cub)+len(mon))]
    for c,(i,a,b) in enumerate(columns):
        # One column represents F_i(z)=z_basis[a] z_basis[b].
        mat[len(sy)+len(cub)+q[a,b]][c] += 1
        for s in unit:
            mat[len(sy)+cub.index(order(a,b,s))][c] += Z[i][s]
            for t in unit:
                j,k = q[order(a,s)],q[order(b,t)]
                mat[rows[order(j,k)]][c] += Z[i][s]*Z[i][t]
    # In the first block, upper triangular pairs record off-diagonal
    # coefficients after adding the transpose and diagonal coefficients
    # before doubling. Characteristic is odd.
    rank = nmod_mat([[t % PRIME for t in row] for row in mat],PRIME).rank()
    assert rank==len(columns)-6
    partial = mat[:-len(mon)]
    first = nmod_mat([[t % PRIME for t in row] for row in partial],PRIME).rank()
    assert first==len(columns)-10
    if n==11:
        assert fmpq_mat(mat).rank()==rank and fmpq_mat(partial).rank()==first
    return dict(matrix=Z,rows=len(mat),columns=len(columns),rank=rank,two_identities=first)


def deletion(n):
    # Independent of build(). These are the trace columns in covector
    # coordinates from the original single-configuration calculation.
    F = Fiber(fixture(n,17*n+1))
    M = F.trace_map()
    full = modular_rank(M)
    assert full==comb(n,2)*(4*n-19)-comb(4*n-15,2)+10
    out=[]
    for k in range(n-5,n):
        selected = [F.pairs.index((0,i)) for i in range(1,k+1)]
        cols = np.unique(np.concatenate([F.blocks[i][0] for i in selected]))
        assert len(cols)==k*comb(n-1,2)-comb(k,2)
        deleted = np.ones(len(F.partition_ids),dtype=bool)
        deleted[cols] = False
        # Remove all prescribed scalar columns. Every entry on a prescribed
        # face then vanishes including those arising from triple overlaps.
        remaining = M[:,deleted]
        assert not np.any(remaining.reshape(len(F.pairs),F.width,-1)[selected])
        rank = modular_rank(remaining)
        defect = full-k*(4*n-19)-rank
        assert defect==comb(k-n+5,2)
        out.append(dict(prescribed=k,remaining_columns=remaining.shape[1],rank=rank,defect=defect))
    return dict(full=full,stars=out)


if __name__=="__main__":
    print(json.dumps(dict(prime=PRIME,induction={n:build(n) for n in (11,12,13)},
                          direct={n:deletion(n) for n in (11,12,13)}),indent=2))

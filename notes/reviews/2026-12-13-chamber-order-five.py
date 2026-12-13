"""Independent finite chamber sum. Requires python-flint."""
from collections import defaultdict
from fractions import Fraction as Q
from hashlib import sha256
from itertools import permutations, product
from math import factorial, prod
from pathlib import Path
import json

from flint import fmpq, fmpq_mpoly_ctx


# Positions of flags as they occur in the prescribed ordered Wilson lists
# followed by four ordered bulk triples. An edge goes to its later flag.
flags = (0, 1, 2, 3, 4, 5, 0, 3, 6, 1, 6, 7, 4, 7, 8, 2, 5, 8)
owners = tuple(range(6)) + tuple(b for b in range(6, 10) for _ in range(3))
pairs = tuple((flags.index(e), 17 - flags[::-1].index(e)) for e in range(9))
edges = tuple((owners[i], owners[j]) for i,j in pairs)


def exterior():
    """Direct wedge in the 18-dimensional space of differential forms."""
    def row(p, i):
        def col(v):
            if v >= 6:
                return 6 + 3*(v - 6) + i
            if i == int(v >= 3):
                return v
        return [(col(v), w) for v,w in zip(p,(1,-1)) if col(v) is not None]

    forms = {(0, ()): 1}
    for p in edges:
        out = defaultdict(int)
        # Omit the factor two from the barred numerator.
        for k in range(3):
            for (i,u), (j,v) in product(row(p,(k+1)%3),row(p,(k+2)%3)):
                for (mask, axes), value in forms.items():
                    if i == j or mask & (1<<i | 1<<j):
                        continue
                    n = (mask>>i).bit_count() + (mask>>j).bit_count() + (i>j)
                    out[mask | 1<<i | 1<<j, axes+(k,)] += value*u*v*(-1)**n
        forms = {key:v for key,v in out.items() if v}
    assert all(mask == (1<<18)-1 and abs(v) == 1 for (mask, _),v in forms.items())
    # Calculate flag sign directly by contracting the nearest first flag
    # with its mate, then removing this pair.
    rem = list(flags)
    sign = (-1)**(len(edges)+4)
    while rem:
        mate = rem.index(rem[0], 1)
        sign *= (-1)**(mate-1)
        rem.pop(mate)
        rem.pop(0)
    return sign, {word:v for (_,word), v in forms.items()}


def determinant(a):
    if not a:
        return 1
    return sum((-1)**j * x * determinant([r[:j]+r[j+1:] for r in a[1:]])
               for j,x in enumerate(a[0]) if x)


def spectral():
    """Cramer numerators of the voltages. Pin B, first keep A variable."""
    ctx = fmpq_mpoly_ctx.get([f't{i}' for i in range(9)])
    t = ctx.gens()
    # Five columns A and the four internal vertices.
    def coord(v):
        return 0 if v < 3 else v-5 if v >= 6 else None
    lap = [[0]*5 for _ in range(5)]
    for z,(a,b) in zip(t,edges):
        inc = [int(coord(a)==j)-int(coord(b)==j) for j in range(5)]
        for i,j in product(range(5),repeat=2):
            lap[i][j] += inc[i]*inc[j]*z
    local = [row[1:] for row in lap[1:]]
    U,T = determinant(local), determinant(lap)
    h = [U]*3+[0]*3
    for j in range(4):
        h.append(determinant([row[:j]+[-lap[i+1][0]]+row[j+1:]
                              for i,row in enumerate(local)]))
    M = [h[a]-h[b] for a,b in edges]
    one = (1,)*9
    assert sum(t[i]*M[i] for i in range(3)) == T
    return prod(t),M,int(U(*one)),int(T(*one))


def total_heat(p):
    """Integrate one coordinate at a time by exact antiderivatives."""
    pinned = p*0
    half = fmpq(1,2)
    for i in range(9):
        def free(f):
            q = f.integral(i)
            return q.subs({i:1}) - q.subs({i:half})
        pinned = free(pinned) + p.subs({i:1})
        p = free(p)
    return Q(str(pinned))


def gap_table():
    """Degree-two cubature built from the seven nonconstant Hadamard columns."""
    # At node j a free gap i is 3/4 + sign(j,i)/sqrt(48).
    # The pair (a,b) codes a/4 + b/sqrt(48).
    table = defaultdict(int)
    for j in range(8):
        for pinned in range(-1,7):
            s = [(0,0)]
            for i in range(7):
                a,b = s[-1]
                da,db = (4,0) if i==pinned else (3,(-1)**(j&(i+1)).bit_count())
                s.append((a+da,b+db))
            dif = [(a-c,b-d) for a,b in s for c,d in s]
            for i,(a,b) in enumerate(dif):
                for k,(c,d) in enumerate(dif):
                    table[pinned>=0,i,k] += 3*a*c+b*d
    return table


def axis_moments(axis, ext, table):
    slots = range(3*axis,3*axis+3)
    pairs = {tuple(i for i,k in enumerate(axes) if k==axis) for axes in ext}
    sums = {key:defaultdict(lambda:[0,0]) for key in pairs}
    count = 0
    # Slot order fixed, choose their positions among 8 in increasing order.
    for permutation in permutations(range(8)):
        if not permutation[0] < permutation[1] < permutation[2]:
            continue
        count += 1
        pos = [permutation[3]]*6 + list(permutation[4:])
        for i,k in enumerate(slots):
            pos[k] = permutation[i]
        energy = sum((pos[a]-pos[b])**2 for a,b in edges)
        ids = [8*pos[a]+pos[b] for a,b in edges]
        for i,k in pairs:
            term = sums[i,k][energy]
            term[0] += table[False,ids[i],ids[k]]
            term[1] += table[True,ids[i],ids[k]]
    return count, sums


def replay():
    sign,ext = exterior()
    t,M,U,T = spectral()
    table = gap_table()
    nx,X = axis_moments(0,ext,table)
    ny,Y = axis_moments(1,ext,table)
    heat = {}
    energies = defaultdict(Q)
    for axes,w in sorted(ext.items()):
        x,y,bars = [tuple(i for i,d in enumerate(axes) if d==k) for k in range(3)]
        if bars not in heat:
            heat[bars] = total_heat(t*prod(M[i] for i in bars))
        levels = defaultdict(int)
        for u,(a,b) in X[x].items():
            for v,(c,d) in Y[y].items():
                levels[u+v] += a*d+b*c
        for h,q in levels.items():
            energies[h] += w*heat[bars]*q
    scale = Q(sign*2**4*factorial(8)*factorial(4), 2**13*(8*48)**2*U*T**5)
    answer = scale*sum(a/k**9 for k,a in energies.items())
    truth = json.loads((Path(__file__).resolve().parents[2] /
                        'explore/line-defects/4d-cs-crossing/chambers/path5.json').read_text())
    digest = sha256(str(answer).encode()).hexdigest()
    assert answer == Q(truth['value']) and digest == truth['sha256']
    assert (U,T,len(ext),len(energies),nx*ny*9*14) == (
        *truth['spectral_terms'],truth['exterior_terms'],truth['energy_levels'],truth['charts'])
    return dict(charts=nx*ny*9*14,axis_orders=[nx,ny],flag_and_bulk_sign=sign,
                exterior_terms=len(ext),U=U,T=T,spectral_integrals=len(heat),
                energy_levels=len(energies),floor_times_10_to_40=answer*10**40//1,
                answer_sha256=digest,
                heat={''.join(map(str,k)):str(q) for k,q in sorted(heat.items())})


if __name__=='__main__':
    print(json.dumps(replay(),indent=2))

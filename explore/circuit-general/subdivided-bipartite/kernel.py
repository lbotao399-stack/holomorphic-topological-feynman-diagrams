"""Integrate a subdivided K3,4 by conditioning on its three terminal positions."""
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations, product
from math import factorial
from pathlib import Path
import sys

from flint import fmpq, fmpq_mpoly_ctx, fmpz_mat

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE.parents[2]/"code"), str(HERE.parent/"cores")]
from htk.graph import Graph
from htk.linalg import perm_sign
from odd_three_point import star, _with_measure

CORE = tuple((i,j) for i in range(3) for j in range(3,7))
CONTEXT = fmpq_mpoly_ctx.get(("v","u","w","perimeter","t1","t2","z1","z2","b1","b2"))


def add_at(key, i, n=1):
    return key[:i] + (key[i]+n,) + key[i+1:]


def as_fraction(value):
    return F(int(value.p), int(value.q))


@lru_cache(maxsize=None)
def tree_pairs(edges):
    """Original cofactor signs. Edge zero is the virtual holomorphic column."""
    graph = Graph(1+max(max(e) for e in edges), edges)
    cycles = graph.cycle_matrix()
    def minor(cols):
        return int(fmpz_mat([[row[e] for e in cols] for row in cycles]).det())
    rows = []
    for top in combinations(range(1,len(edges)), graph.loops):
        hol = tuple(e for e in range(len(edges)) if e not in top)
        sign = perm_sign(top+hol)*minor(top)*minor(hol)
        if sign:
            rows.append((top, sign))
    return tuple(rows)


def local_terms(pattern, degree):
    """Conditional Gaussian at one satellite. Kinds 0,1,2 are real, holomorphic and source."""
    slots = tuple((kind,i) for i,kind in enumerate(pattern) if kind >= 0) + ((2,None),)*degree
    terms = Counter()
    def expand(slots, powers, ell, projections, weight):
        if not slots:
            terms[powers,ell,projections] += weight
            return
        (kind,i), rest = slots[0],slots[1:]
        # A leg has mean sum_j g_j/G (X_i-X_j). A source has mean sum_j g_j X_j/G.
        for j in range(3):
            if j == i:
                continue
            p = add_at(powers,j)
            if i:
                expand(rest,p,ell+1,add_at(projections,2*kind+i-1),weight)
            if j:
                sign = 1 if kind == 2 else -1
                expand(rest,p,ell+1,add_at(projections,2*kind+j-1),sign*weight)
        for pos,(other,_) in enumerate(rest):
            if kind == other == 0:
                factor = F(1,2)
            elif {kind,other} == {1,2}:
                factor = -1
            else:
                continue
            expand(rest[:pos]+rest[pos+1:],powers,ell+1,projections,factor*weight)
    expand(slots,(0,0,0),0,(0,)*6,F(1,factorial(degree)))
    return {k:v for k,v in terms.items() if v}


@lru_cache(maxsize=None)
def star_terms(pattern, degree):
    terms = Counter()
    for (powers,ell,projections), weight in local_terms(pattern, degree).items():
        beta = tuple(F(1,2)+int(kind >= 0)+k for kind,k in zip(pattern,powers))
        for sides, value in star(beta, F(3,2)+ell).items():
            terms[sides+projections] += weight*value
    return {k:v for k,v in terms.items() if v}


def polynomial(terms, shift):
    return CONTEXT.from_dict({tuple(a+b for a,b in zip(key,shift)): fmpq(v.numerator,v.denominator)
                              for key,v in terms.items()})


@lru_cache(maxsize=None)
def star_bank(special,degree):
    patterns = [bits for bits in product(*([(-1,), (0,1), (0,1)] if special else [(0,1)]*3))
                if 0 in bits and (special or 1 in bits)]
    rows = {p:star_terms(p,degree) for p in patterns}
    shift = tuple(-min(key[i] for row in rows.values() for key in row) for i in range(4))+(0,)*6
    return {p:polynomial(row,shift) for p,row in rows.items()}, shift


@lru_cache(maxsize=None)
def terminal_wick(counts):
    """Terminal Gaussian numerator in the three effective opposite-side conductances."""
    if not any(counts):
        return {(0,0,0):F(1)}
    i = next(j for j,m in enumerate(counts) if m)
    left = add_at(counts,i,-1)
    terms = Counter()
    for j,m in enumerate(left):
        if not m:
            continue
        if i//2 == j//2 == 0:
            factor = F(m,2)
        elif {i//2,j//2} == {1,2}:
            factor = F(m)
        else:
            continue
        # For terminals 1 and 2 the off-diagonal adjugate is s_0.
        sides = (0,) if i%2 != j%2 else (0,1+i%2)
        for powers,value in terminal_wick(add_at(left,j,-1)).items():
            for side in sides:
                terms[add_at(powers,side)] += factor*value
    return dict(terms)


def source_integrand(degrees,edges=CORE):
    """Terminal polynomial after all satellite integrations, grounding terminal 0."""
    left,right,*at_stars = degrees
    banks = [star_bank(j == 0,k) for j,k in enumerate(at_stars)]
    shift = list(map(sum,zip(*(s for _,s in banks))))
    direct = [(e,i,j) for e,(i,j) in enumerate(edges) if max(i,j)<3]
    for _,i,j in direct:
        shift[3-i-j] += 3
    terminal = CONTEXT.constant(1)/(factorial(left)*factorial(right))
    terminal *= CONTEXT.gen(8)**left * CONTEXT.gen(9)**right
    edge_index = {e:i for i,e in enumerate(edges)}
    total = CONTEXT.constant(0)
    for top,sign in tree_pairs(edges):
        term = terminal
        for j,(bank,_) in enumerate(banks, start=3):
            indices = tuple(edge_index[i,j] for i in range(3))
            pattern = tuple(-1 if e == 0 else int(e not in top) for e in indices)
            term = term*bank[pattern]
        for e,i,j in direct:
            offset = 4 if e in top else 6
            xi = CONTEXT.gen(offset+i-1) if i else CONTEXT.constant(0)
            xj = CONTEXT.gen(offset+j-1) if j else CONTEXT.constant(0)
            term = term*(xi-xj)/2
        total += sign*term
    return total, tuple(shift)


def derivative_groups(integrand, shift):
    """Sum terminal Wick contractions before applying opposite-side derivatives."""
    result = Counter()
    for ex, c in integrand.terms():
        p = tuple(int(x)-y for x,y in zip(ex,shift))
        for marks,w in terminal_wick(p[4:]).items():
            # The terminal triangle measure is symmetric in its three side lengths.
            pairs = tuple(sorted(zip(p[:3],marks)))
            result[pairs,p[3]] += w*as_fraction(c)
    return {key:v for key,v in result.items() if v}


@lru_cache(maxsize=131072)
def differentiate(power, perimeter, count):
    """(-d/d(a^2))^count acting on a^power times the full perimeter to its power."""
    if not count:
        return {(power,perimeter):F(1)}
    out = Counter()
    for (p,c),v in differentiate(power,perimeter,count-1).items():
        if p:
            out[p-2,c] -= v*p/2
        if c:
            out[p-1,c-1] -= v*c/2
    return {key:v for key,v in out.items() if v}


def reduced_moments(groups,raise_dimension=False):
    moments = Counter()
    for (pairs,c), weight in groups.items():
        d = sum(m for _,m in pairs)
        shifts = ((1,1,0),(1,0,1),(0,1,1)) if raise_dimension else ((0,0,0),)
        for increments in shifts:
            (a,i),(b,j),(w,k) = [(p,m+step) for (p,m),step in zip(pairs,increments)]
            for (p,s),x in differentiate(a,c,i).items():
                for (q,t),y in differentiate(b,s,j).items():
                    for (r,v),z in differentiate(w,t,k).items():
                        # One side is fixed at one. Choose the ordering canonically.
                        sides = tuple(sorted((p,q,r)))
                        moments[d+int(raise_dimension),sides,v] += weight*x*y*z
    return {key:v for key,v in moments.items() if v}


def integrate_moments(moments):
    ans = [F(0),F(0)]
    for (d,(a,b,_),c),weight in moments.items():
        for i,x in enumerate(_with_measure(a,b,c,F(3,2)+d)):
            ans[i] += weight*x
    return tuple(ans)

"""Finite scalar reduction over Q(s), in one residue class, for a fixed cotree list.

Shortened vectors omit the final edge. Python's Fraction represents exact
Schwinger powers. All returned generators at s=1 have the original coefficients.
Small graphs only in practice. The number of admissible vectors can be large.
"""
from fractions import Fraction as Q
from functools import cache
from itertools import combinations, product
from math import ceil
from collections import Counter

from flint import fmpq_poly
from sympy import QQ
from sympy.polys.fields import field

K, z = field('z', QQ)
s = z+1


def add(a, b):
    return tuple(x+y for x, y in zip(a, b, strict=True))


def row_add(row, src, coefficient):
    if coefficient:
        for j, value in src.items():
            v = row.get(j, K.zero) + coefficient*value
            if v:
                row[j] = v
            elif j in row:
                del row[j]


def eliminate(matrix, row, rhs):
    """Incremental forward elimination. Return the residual right side at dependence."""
    while row:
        i = min(row)
        u = row[i]
        if i not in matrix:
            matrix[i] = ({j:v/u for j,v in row.items()}, {j:v/u for j,v in rhs.items()})
            return None
        x, y = matrix[i]
        row_add(row, x, -u)
        row_add(rhs, y, -u)
    return rhs


def relation(matrix, index):
    """A scalar differential equation for one entry of a rational first-order system."""
    pivots = {}
    u = {index:K.one}
    for i in range(len(matrix)+1):
        rel = eliminate(pivots, u.copy(), {i:K.one})
        if rel is not None:
            denominator = K.one.denom
            for v in rel.values():
                denominator = denominator.lcm(v.denom)
            out = {}
            for order, v in rel.items():
                c = (K(denominator)*v)
                assert c.denom.is_ground
                for (degree,), a in c.numer.items():
                    out[order,degree] = Q(str(a/c.denom[(0,)]))
            return out
        nxt = {}
        for j, c in u.items():
            row_add(nxt,{j:K.one},c.diff(z))
            row_add(nxt,matrix[j],c)
        u = nxt
    raise ArithmeticError("A rank-R system has scalar order <= R.")


def indicial(equation):
    """Group z^j f^(i) by shift from the leading coefficient."""
    h = max(i-j for i,j in equation)
    x = fmpq_poly([0,1])
    polynomials = {}
    for (i,j), c in equation.items():
        offset = h-i+j
        p = fmpq_poly(c.numerator)/c.denominator
        for k in range(i):
            p *= x-k
        polynomials[offset] = polynomials.get(offset, fmpq_poly(0))+p
    assert polynomials[0]
    exceptional = sorted(int(k) for k,_ in polynomials[0].roots() if k >= 0 and k == int(k))
    return h, polynomials, exceptional


def shift_polynomial(v):
    return fmpq_poly([v.get((j,),0) for j in range(v.degree()+1)])


def valuation(v):
    assert v
    return min(i for (i,) in v.numer) - min(i for (i,) in v.denom)


def polar_terms(v):
    """Coefficients from the leading power of z through z^0."""
    if not v or valuation(v)>0:
        return {}
    d = min(i for (i,) in v.denom)
    a, b = shift_polynomial(v.numer), shift_polynomial(v.denom).right_shift(d)
    out = []
    for k in range(d+1):
        out.append((a[k] - sum(b[k-i]*out[i] for i in range(k))) / b[0])
    return {k-d:Q(str(c)) for k,c in enumerate(out) if c}


class Reduction:
    """Compute reductions for one rational residue vector.

    vertices contains full 0/1 indicator tuples. heights may be any choice
    satisfying Section 2. first_q belongs to (0,1], edge residues to (0,1].
    """
    def __init__(self, vertices, heights, first_q, residues):
        self.E = len(vertices[0])
        self.n = sum(vertices[0])
        assert self.E >= 2 and all(sum(v) == self.n for v in vertices)
        assert len(set(vertices)) == len(vertices) == len(heights)
        self.V = {v[:-1]:w for v,w in zip(vertices,heights,strict=True)}
        self.coeff = {v:s**w for v,w in self.V.items()}
        self.first_q = Q(first_q)
        self.residues = tuple(map(Q,residues))
        assert len(self.residues) == self.E and all(0 < a <= 1 for a in self.residues)
        assert 0 < self.first_q <= 1
        assert (self.first_q*self.n-sum(self.residues)) % 1 == 0
        # The minimum of a cotree on an edge subset is its cycle rank.
        self.tests = [(ids,min(sum(v[i] for i in ids) for v in vertices))
                      for l in range(1,self.E) for ids in combinations(range(self.E),l)]
        self.low = [(q,a) for j in range(self.E) for q in (self.first_q+j,)
                    for a in self.level(q)]
        self.position = {item:i for i,item in enumerate(self.low)}
        self.system = [self.derivative(q,a) for q,a in self.low]
        self.equations = [relation(self.system,i) for i in range(len(self.low))]
        self.rules = [indicial(row) for row in self.equations]
        self.exceptions = [(i,k) for i,(_,_,ids) in enumerate(self.rules) for k in ids]
        self.bound = self.E+max([0]+[k for i,k in self.exceptions])

    def full(self,q,a):
        return tuple(a)+(self.n*q-sum(a),)

    @cache
    def level(self, q):
        possibilities = [[r+i for i in range(ceil(q-r))] for r in self.residues[:-1]]
        out = []
        for a in product(*possibilities):
            p = self.full(q,a)
            if all(sum(p[i] for i in ids) > q*h for ids,h in self.tests):
                out.append(a)
        return tuple(out)

    @cache
    def lowering(self,q):
        assert q > self.E
        size = len(self.level(q))
        pivots = {}
        for b in self.level(q-1):
            for i in range(-1,self.E-1):
                row = {add(b,v):c for v,c in self.coeff.items() if i < 0 or v[i]}
                rhs = {b:K.one if i < 0 else K(b[i]/(q-1))}
                eliminate(pivots,row,rhs)
                if len(pivots) == size:
                    break
            if len(pivots) == size:
                break
        assert len(pivots) == size
        out = {}
        for i in sorted(pivots,reverse=True):
            row, rhs = pivots[i]
            assert row[i] == 1
            for j,c in row.items():
                if i != j:
                    row_add(rhs,out[j],-c)
            out[i] = rhs
        return out

    @cache
    def row(self,q,a):
        if q <= self.E:
            return {self.position[q,a]:K.one}
        answer = {}
        for b,c in self.lowering(q)[a].items():
            row_add(answer,self.row(q-1,b),c)
        return answer

    def derivative(self,q,a):
        result = {}
        for v,w in self.V.items():
            if w:
                row_add(result,self.row(q+1,add(a,v)),-K(q)*w*s**(w-1))
        return result

    @cache
    def shifts(self,index,k):
        """Equation (5), expanding the finite exceptional rows only."""
        q,a = self.low[index]
        if k == 0:
            return {(q,a):Q(1)}
        terms = {(0,a):K.one}
        result = {}
        binomial = Q(1)
        for l in range(1,k+1):
            new = {}
            binomial *= -(q+l-1)/l
            for (_,b), coeff in terms.items():
                for v,w in self.V.items():
                    if w:
                        row_add(new, {(l,add(b,v)):coeff}, self.coeff[v]-1)
            terms = new
            for (_,b), coeff in terms.items():
                c = Q(str(coeff.numer.get((k,),0)/coeff.denom[(0,)]))
                if c:
                    result[q+l,b] = c*binomial
        return result

    @cache
    def taylor(self,index,k):
        """Express [z^k] f_index using the exceptional rows as formal generators."""
        _, polys, roots = self.rules[index]
        if k in roots:
            return {(index,k):Q(1)}
        result = Counter()
        for offset,p in polys.items():
            if not offset or offset > k:
                continue
            coefficient = Q(str(-p(k-offset)/polys[0](k)))
            if coefficient:
                for j,b in self.taylor(index,k-offset).items():
                    result[j] += coefficient*b
        return {j:b for j,b in result.items() if b}

    def exceptional_row(self,q,a):
        out = Counter()
        for i,r in self.row(q,a).items():
            for h,c in polar_terms(r).items():
                for key,b in self.taylor(i,-h).items():
                    out[key] += c*b
        return {key:c for key,c in out.items() if c}

    def evaluate(self,q,a):
        out = Counter()
        for (i,k),c in self.exceptional_row(q,a).items():
            for key,b in self.shifts(i,k).items():
                out[key] += c*b
        return {key:c for key,c in out.items() if c}

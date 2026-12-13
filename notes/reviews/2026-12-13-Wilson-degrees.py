"""Independent check using matrix units, fresh colors, and actual occupations."""
from collections import Counter
from functools import cache
from itertools import combinations
from math import prod
from fractions import Fraction as Q
import json
from pathlib import Path
import sympy as sy


@cache
def linear_factors(offsets):
    # Product of x+r for r in offsets, in ascending powers.
    out = [1]
    for r in offsets:
        q = [0]*(len(out)+1)
        for i,s in enumerate(out):
            q[i] += s*r
            q[i+1] += s
        out = q
    return tuple(out)


def matrix_words(v):
    """All nonzero nested commutators modulo relabeling of matrix indices ≥2."""
    p = []
    def rec(i,j,d,sign):
        if len(p)==v-1:
            # E_ij bracket E_10. The last trace contraction is already done.
            if j==1:
                yield tuple(p)+((i,0),),d,sign
            if i==0:
                yield tuple(p)+((1,j),),d,-sign
            return
        for k in range(d+1):
            # Pairing with E_jk leaves E_ik, with E_ki leaves -E_kj.
            # The matrices on the line carry transposed indices.
            depth = max(d,k+1)
            p.append((k,j))
            yield from rec(i,k,depth,sign)
            p[-1] = (i,k)
            yield from rec(k,j,depth,-sign)
            p.pop()
    yield from rec(0,1,2,1)


def entry(unit_word,occupied,d,target):
    # Act on x_target**m in Sym^m. Keep the offset from m at target.
    count = [0]*d
    scalar = 1
    shifts = []
    for i in reversed(occupied):
        x,y = unit_word[i]
        if y==target:
            shifts.append(count[y])
        elif count[y]:
            scalar *= count[y]
        else:
            return None
        count[x] += 1
        count[y] -= 1
    if any(count):
        return None
    assert shifts.pop(0)==0  # bracket entry m
    return scalar,tuple(sorted(shifts))


def compute(orders):
    assert len(set(map(len,orders)))==1
    v = len(orders[0])
    counts = [Counter() for _ in orders]
    classes = 0
    for word,d,sign in matrix_words(v):
        classes += 1
        for seq,out in zip(orders,counts):
            for t in (0,1):
                term = entry(word,seq,d,t)
                if term:
                    scalar,shifts = term
                    out[d,shifts] += sign*(1-2*t)*scalar
    colors = []
    for row in counts:
        result = Counter()
        for (d,shifts),integer in row.items():
            f = linear_factors(shifts)
            g = linear_factors(tuple(-j for j in range(2,d)))
            for i,x in enumerate(f):
                for j,y in enumerate(g):
                    result[i,j] += Q(integer*x*y,2)
        colors.append({k:v for k,v in result.items() if v})
    return classes,colors


ORDERS = {
    3: ['012','102'],
    5: ['01234','10234','13204','12430','43021'],
    7: ['0123456','1023456','6310452','6143025','1026543','4106325',
        '4152063','5631204','5462013','4056132'],
}


def determinant(k):
    value = 1
    for r in range(1,k+1):
        n = 2*r
        layer = prod(n*n-(2*t)**2 for t in range(r+1,k+1))
        value *= n**2*(2*n**3)**(r-1)*layer**(2*r-1)
        for sign in (1,-1):
            vals = [(m-1)*(m+1+sign*n) for m in range(1,r+1)]
            value *= prod(b-a for a,b in combinations(vals,2))
    return abs(value)


def samples(k):
    return [(s*2*r,m) for r in range(1,k+1)
            for s in (1,-1) for m in range(1+int(s<0),r+1)]


def scalar(poly,n,m):
    return sy.Rational(sum(c*m**i*n**j for (i,j),c in poly.items()))


def trace(v,n,m):
    den = 2*(n-1)*m*(m+n)
    top = Q(n*(m+n),m+1)
    low = Q(n*m,n+m-1)
    expr = ((top-1)*m**(v+1)+(low-1)*(-m-n)**(v+1)
            +(n*n-top-low)*(-1)**(v+1)+(-n)**(v+1))
    return expr/den


def check():
    chamber = Path(__file__).resolve().parents[2]/'explore/line-defects/4d-cs-crossing/chambers'
    actual = json.loads((chamber/'degree.json').read_text())
    tests = {}
    for h,d,c in actual['nodes_order_size_determinant']:
        assert d==(h//2)**2 and abs(int(c))==determinant(h//2)
        tests[h] = str(abs(int(c)))
    natural = {}
    cases = {}
    trace_tests = 0
    for v in range(2,8):
        labels = ORDERS.get(v,['0123456'[:v]])
        classes,polys = compute([tuple(map(int,p)) for p in labels])
        natural[v] = f = polys[0]
        for n in range(2,11):
            for m in range(1,10):
                assert scalar(f,n,m)==trace(v,n,m)
                trace_tests += 1
        if v%2==0:
            assert not any(j==0 for i,j in f)
            continue
        k = v//2
        g = polys[1]
        keys = set(f)|set(g)|{(i,j+1) for i,j in natural[v-1]}
        assert all(f.get((i,j),0)-g.get((i,j),0)==-natural[v-1].get((i,j-1),0)
                   for i,j in keys)
        # Use signed physical samples and the leading m power as the last column.
        rows = []
        n,m = sy.symbols('n m')
        for poly in polys:
            assert max(i+j for i,j in poly)<=2*k
            assert {i:c for (i,j),c in poly.items() if not j}=={2*k:1}
            a = sum(c*m**i*n**j for (i,j),c in poly.items())
            assert sy.expand(a-a.subs(m,-n-m))==0
            assert sy.expand(a.subs(m,1)-a.subs({m:1,n:-n}))==0
            rows.append([scalar(poly,t,d) for t,d in samples(k)]+[1])
        det = sy.Matrix(rows).det()
        assert det!=0 and len(rows)==k*k+1
        cases[v] = dict(words=labels,matrix_unit_classes=classes,
                        independent_colors=len(rows),evaluation_determinant=str(det))
    return dict(sample_absolute_determinants=tests,natural_trace_tests=trace_tests,paths=cases)


if __name__=='__main__':
    print(json.dumps(check(),indent=2))

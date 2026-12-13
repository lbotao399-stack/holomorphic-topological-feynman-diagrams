"""Individual ordered Wilson integrals with arbitrary endpoint derivatives.

Use Graph(A,B,triples,jets).enclose(cosine,depth,degree). The pair is a
rational lower and upper bound on the scalar after removing
(sin(theta)/(2*pi))**E / z**(E-v+sum(jets)). The sign of the flag order
is included. No combinatorial weight, color or coupling is included.
Designed as a finite exact reference method. Cost grows rapidly with size.
"""
from collections import defaultdict
from fractions import Fraction as Q
from itertools import combinations, permutations, product
from math import comb, factorial, prod


def merge(*terms):
    out = defaultdict(int)
    for scale,poly in terms:
        for monomial,value in poly.items():
            out[monomial] += scale*value
    return {e:v for e,v in out.items() if v}


def multiply(*factors):
    """All polynomials are sparse maps from exponent tuples to coefficients."""
    out = factors[0]
    for factor in factors[1:]:
        copy = defaultdict(int)
        for a,v in out.items():
            for b,w in factor.items():
                copy[tuple(i+j for i,j in zip(a,b,strict=True))] += v*w
        out = {e:v for e,v in copy.items() if v}
    return out


def evaluate(poly,point):
    return sum(value*prod(x**n for x,n in zip(point,key,strict=True) if n)
               for key,value in poly.items())


def unit(size,cols):
    p = [0]*size
    for k in cols:
        p[k] += 1
    return {tuple(p): 1}


def parity(row):
    return (-1)**sum(i>j for i,j in combinations(row,2))


def incidence_det(rows):
    """Elimination on grounded oriented incidence vectors."""
    done = {}
    sign = 1
    for row in rows:
        d = dict(row)
        for index, pivot in done.items():
            if index in d:
                c = d.pop(index)
                for j,v in pivot.items():
                    d[j] = d.get(j,0)-c*v
                    if not d[j]:
                        del d[j]
        if not d:
            return 0
        p = min(d)
        val = d.pop(p)
        assert abs(val)==1
        sign *= val
        done[p] = {k:v*val for k,v in d.items()}
    return sign*parity(done)


def orders(line,bulk):
    """All linear orders of one oblique coordinate including the origin -1."""
    for places in combinations(range(len(line)+len(bulk)+1),len(line)):
        for other in permutations([-1]+bulk):
            a,b = iter(line),iter(other)
            yield tuple(next(a) if j in places else next(b)
                        for j in range(len(line)+len(other)))


def gaps(order,i,j,base,size):
    x,y = (order.index(v) if v in order else order.index(-1) for v in [i,j])
    return merge(*[((1 if x>y else -1),unit(size,[base+k]))
                   for k in range(min(x,y),max(x,y))])


def absolute(poly):
    return {k:abs(v) for k,v in poly.items()}


class Graph:
    def __init__(self,first,second,triples,jets=None):
        # Edges are labels, each occurring twice in the lists of flags.
        self.first,self.second,self.triples = tuple(first),tuple(second),tuple(map(tuple,triples))
        self.m,self.l,self.v = len(first),len(first)+len(second),len(triples)
        assert self.m and self.l>self.m and all(len(t)==3 for t in self.triples)
        self.jets = tuple(jets) if jets is not None else (0,)*self.l
        assert len(self.jets)==self.l and all(isinstance(j,int) and j>=0 for j in self.jets)
        self.h = (self.v+self.l)//2
        self.E,self.D = self.h+self.v,self.l+2*self.v
        self.bulk = list(range(self.l,self.l+self.v))
        self.size = self.E+self.D
        slots = list(self.first+self.second)+[edge for row in self.triples for edge in row]
        owner = list(range(self.l))+[b for b in self.bulk for _ in range(3)]
        self.labels = sorted(set(slots))
        pairs = [tuple(i for i,label in enumerate(slots) if label==e) for e in self.labels]
        assert len(pairs)==self.E and all(len(p)==2 for p in pairs)
        self.edges = [(owner[i],owner[j]) for i,j in pairs]
        self.powers = (1,self.h+sum(self.jets),self.E)
        decorations = self.jets+(0,)*(3*self.v)
        self.j = [decorations[i]+decorations[j] for i,j in pairs]
        self.sign = (parity([k for p in pairs for k in p]) *
                     (-1)**(self.E+self.v+sum(decorations[i] for i,j in pairs)))
        self.scale = (self.sign*2**(self.h-1)*factorial(self.E-1)
                      *factorial(self.powers[1]-1))
        self.zero = self.exterior_zero()
        if self.zero:
            return
        self.U,self.T,self.M = self.forests()
        self.wedge = list(self.numerators())
        self.zero = not self.wedge
        self.times = [unit(self.size,[i]) for i in range(self.E)]

    def exterior_zero(self):
        # Include every nonempty induced edge set using no more than one line.
        for line in [list(range(self.m)),list(range(self.m,self.l))]:
            for r in range(1,len(line)+self.v+1):
                for chosen in combinations(line+self.bulk,r):
                    e = sum(a in chosen and b in chosen for a,b in self.edges)
                    v = sum(x>=self.l for x in chosen)
                    if e and 2*e >= 3*v+r-v-(3 if v==r else 1):
                        return True
        return False

    def forests(self):
        left,right = self.v,self.v+1

        def node(i):
            return (left if i<self.m else right) if i<self.l else i-self.l

        edges = [(node(i),node(j)) for i,j in self.edges]
        U,T,M = {},{},[{} for _ in edges]
        for n in (self.v,self.v+1):
            for selected in combinations(range(self.E),n):
                groups = list(range(self.v+2))
                for index in selected:
                    i,j = (groups[t] for t in edges[index])
                    groups = [i if z==j else z for z in groups]
                if len(set(groups)) != self.v+2-n:
                    continue
                monomial = unit(self.size,selected)
                if n==self.v+1:
                    T.update(monomial)
                elif groups[left]!=groups[right]:
                    U.update(monomial)
                    for f,(i,j) in zip(M,edges):
                        value = int(groups[i]==groups[left])-int(groups[j]==groups[left])
                        if value:
                            f[next(iter(monomial))] = value
        assert U and T
        return U,T,M

    def numerators(self):
        def coordinate(i,which):
            if i>=self.l:
                return self.l+3*(i-self.l)+which
            if which==int(i>=self.m):
                return i
            return None

        rows = []
        for i,j in self.edges:
            current = []
            for axis in range(3):
                row = [(coordinate(i,axis),1),(coordinate(j,axis),-1)]
                current.append([(x,v) for x,v in row if x is not None])
            rows.append(current)
        for chosen in combinations(range(self.E),self.v):
            for axes in product([0,1],repeat=self.v):
                omit = [2]*self.E
                for i,d in zip(chosen,axes):
                    omit[i] = d
                det = incidence_det([row for i,edge in enumerate(rows)
                                     for j,row in enumerate(edge) if j!=omit[i]])
                if det:
                    yield det*(-1)**sum(axes),tuple(omit)

    def ordering_pairs(self):
        for x in orders(list(range(self.m)),self.bulk):
            for y in orders(list(range(self.m,self.l)),self.bulk):
                yield x,y

    def gap_forms(self,x,y):
        assert sorted(x)==[-1]+list(range(self.m))+self.bulk
        assert sorted(y)==[-1]+list(range(self.m,self.l))+self.bulk
        return [(gaps(x,i,j,self.E,self.size),gaps(y,i,j,self.E+len(x)-1,self.size))
                for i,j in self.edges]

    def polynomials(self,x,y,cosine):
        if isinstance(cosine,float):
            raise TypeError("Supply an exact rational cosine")
        c = Q(cosine)
        assert abs(c)<1
        rows = self.gap_forms(x,y)
        terms = []
        for sign,axes in self.wedge:
            terms.append((sign,multiply(*[(self.M[i] if k==2 else rows[i][k])
                                          for i,k in enumerate(axes)])))
        base = unit(self.size,[i for i,p in enumerate(self.j) for _ in range(p+1)])
        numerator = multiply(base,merge(*terms),
                             *[f for f,k in zip(self.M,self.j) for _ in range(k)])
        H0 = merge(*[(1,multiply(t,q,q)) for t,row in zip(self.times,rows) for q in row])
        H1 = merge(*[(2*c,multiply(t,a,b)) for t,(a,b) in zip(self.times,rows)])
        return numerator,self.U,self.T,H0,H1

    def charts(self,cosine):
        for x,y in self.ordering_pairs():
            p = self.polynomials(x,y,cosine)
            if not p[0]:
                continue
            for t in range(self.E):
                for g in range(self.E,self.size):
                    def normalize(poly):
                        out = defaultdict(int)
                        for w,v in poly.items():
                            out[w[:t]+w[t+1:g]+w[g+1:]] += v
                        return {k:v for k,v in out.items() if v}
                    yield tuple(normalize(q) for q in p)

    def enclose(self,cosine,depth,degree):
        if self.zero:
            return Q(0),Q(0)
        if isinstance(cosine,float):
            raise TypeError("Supply an exact rational cosine")
        c = Q(cosine)
        assert abs(c)<1 and depth>=0 and degree>=0
        low = high = Q(0)
        count = self.size-2
        for chart in self.charts(c):
            for box in product(range(depth+1),repeat=count):
                a,b = finite_box(chart,self.powers,c,box,degree)
                low,high = low+a,high+b
            numerator = chart[0]
            outside = (Q(2**(self.v+(self.v+1)*self.powers[1]),2**count)
                       *(8/(1-abs(c)))**self.E * shell_tail(count,depth))
            low += outside*sum(min(0,v) for v in numerator.values())
            high += outside*sum(max(0,v) for v in numerator.values())
        return tuple(sorted((self.scale*low,self.scale*high)))


def shell_tail(d,m):
    # (m+2+j)^d <= (m+2)^d d! binomial(j+d,d), 2^{-1/2} < 3/4.
    return (m+2)**d*factorial(d)*Q(3,4)**(m+1)*4**(d+1)


def finite_box(chart,powers,c,box,degree):
    """Enclosure of one dyadic box by local binomial expansion."""
    c = Q(c)
    numerator,U,T,H0,H1 = chart
    if not numerator:
        return Q(0),Q(0)
    hi = tuple(Q(1,2**j) for j in box)
    lo = tuple(x/2 for x in hi)
    one = unit(len(hi),[])
    series = one
    mass = 1
    for power,poly,lower,upper in [
            (powers[0],U,evaluate(U,lo),evaluate(U,hi)),
            (powers[1],T,evaluate(T,lo),evaluate(T,hi)),
            (powers[2],merge((1,H0),(1,H1)),(1-abs(c))*evaluate(H0,lo),
             evaluate(H0,hi)+evaluate(absolute(H1),hi))]:
        lower,upper = Q(lower),Q(upper)
        assert 0<lower<=upper
        rho = 1-lower/upper
        diff = merge((1,one),(-1/upper,poly))
        term = one
        finite = one
        for j in range(1,degree+1):
            term = multiply(term,diff)
            finite = merge((1,finite),(comb(power+j-1,j),term))
        series = multiply(series,merge((1/upper**power,finite)))
        mass *= (1-rho)**power * sum(comb(power+j-1,j)*rho**j
                                     for j in range(degree+1))
    assert 0<mass<=1
    pos = neg = Q(0)
    for selector in [1,-1]:
        signed = {i:v for i,v in numerator.items() if selector*v>0}
        val = sum(v*prod((b**(n+1)-a**(n+1))/(n+1) for a,b,n in zip(lo,hi,w))
                  for w,v in multiply(signed,series).items())
        if selector==1:
            pos = val
        else:
            neg = val
    return pos+neg/mass,pos/mass+neg

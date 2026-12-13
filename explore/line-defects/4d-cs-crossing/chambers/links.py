"""Two-input Ward-link moments for straight Wilson lines, with exact series bounds.

Link handles a connected nonprincipal graph in the increasing-span orientation.
The separate chain() gives closed values for all derivative words on that graph.
"""
from functools import cache
from collections import defaultdict
from itertools import combinations, permutations, product
from math import prod, factorial, comb

from chamber import Q, Graph, gaps, incidence_det, merge, multiply, parity, unit
from chamber import finite_box, shell_tail


class Link(Graph):
    def __init__(self, line, triples, jets=None, tests=None):
        self.line = tuple(line)
        self.triples = tuple(map(tuple,triples))
        self.l,self.v = len(line),len(triples)
        assert self.l>=2 and self.v>=2
        assert (self.l+self.v)%2==0 and all(len(t)==3 for t in self.triples)
        self.bulk = list(range(self.l,self.l+self.v))
        self.h = (self.v+self.l-2)//2
        self.E,self.D = self.v+self.h,2*self.v+self.l-1
        self.size = self.E+self.D
        self.jets = tuple(jets) if jets is not None else (0,)*self.l
        assert len(self.jets)==self.l and min(self.jets)>=0
        self.tests = tuple(tests) if tests is not None else (1,self.h+sum(self.jets)-1)
        assert len(self.tests)==2 and min(self.tests)>0 and sum(self.tests)==self.h+sum(self.jets)
        slots = list(line)+[z for triple in self.triples for z in triple]
        owner = list(range(self.l))+[b for b in self.bulk for _ in range(3)]
        opened = [slots.index(name) for name in ('X','Y')]
        assert min(opened)>=self.l and all(slots.count(name)==1 for name in ('X','Y'))
        self.labels = sorted(set(slots)-{'X','Y'})
        pairs = [tuple(i for i,label in enumerate(slots) if label==e) for e in self.labels]
        assert len(pairs)==self.E and all(len(p)==2 for p in pairs)
        self.edges = [(owner[i],owner[j]) for i,j in pairs]
        self.mark = [owner[i]-self.l for i in opened]
        self.powers = 1+sum(self.tests),0,self.E
        decorations = self.jets+(0,)*(3*self.v)
        self.j = [decorations[i]+decorations[j] for i,j in pairs]
        self.sign = (parity([k for p in pairs for k in p]+opened) *
                     (-1)**(self.E+self.v+sum(decorations[i] for i,j in pairs)))
        # The determinant includes d(first parameter),d(maximal gap) as first rows.
        self.scale = self.sign*2**self.h*factorial(self.E-1)
        self.m = self.l
        self.zero = self.l==2 or self.exterior_zero() or len(set(self.mark))<2
        if self.zero:
            return
        reached = {0}
        for _ in range(self.v+self.l):
            for i,j in self.edges:
                if i in reached or j in reached:
                    reached.update((i,j))
        if len(reached)!=self.v+self.l:
            self.zero = True
            return
        self.U,self.N = self.rooted()
        self.times = [unit(self.size,[i]) for i in range(self.E)]

    def rooted(self):
        edges = [tuple(max(-1,i-self.l) for i in pair) for pair in self.edges]
        U,N = {},[[{},{}] for _ in edges]
        for r in (self.v,self.v-1):
            for chosen in combinations(range(self.E),r):
                group = list(range(self.v+1))
                for e in chosen:
                    i,j = (group[t] for t in edges[e])
                    group = [i if z==j else z for z in group]
                if len(set(group))!=self.v+1-r:
                    continue
                monomial = unit(self.size,chosen)
                if r==self.v:
                    U.update(monomial)
                else:
                    for e,(i,j) in enumerate(edges):
                        diff = int(group[i]!=group[-1])-int(group[j]!=group[-1])
                        for index,mark in enumerate(self.mark):
                            if diff and group[mark]!=group[-1]:
                                N[e][index][next(iter(monomial))] = diff
        assert U
        return U,N

    def ordering_pairs(self):
        for positions in combinations(range(self.l+self.v),self.l):
            for other in permutations(self.bulk):
                p,q = iter(range(self.l)),iter(other)
                x = tuple(next(p) if i in positions else next(q) for i in range(self.l+self.v))
                for y in permutations([-1]+self.bulk):
                    yield x,y

    def row(self,i,j,axis):
        def coord(v):
            if v>=self.l:
                return self.l+3*(v-self.l)+axis
            return v if v>=0 and axis==0 else None
        return [(coord(k),s) for k,s in [(i,1),(j,-1)] if coord(k) is not None]

    def wedge_terms(self,gap):
        rows = [[self.row(a,b,k) for k in range(3)] for a,b in self.edges]
        first = [(0,1)]
        for chosen in combinations(range(self.E),self.v):
            for axes in product((0,1),repeat=self.v):
                omit = [2]*self.E
                for i,d in zip(chosen,axes):
                    omit[i] = d
                matrix = [first,gap]+[row for k,edge in enumerate(rows)
                                      for j,row in enumerate(edge) if j!=omit[k]]
                det = incidence_det(matrix)
                if det:
                    yield det*(-1)**sum(axes),tuple(omit)

    def wick(self,axes):
        # Coefficient of x^tests[0] in the product of N_eX*x+N_eY.
        row = [unit(self.size,[])]
        p,q = self.tests
        for e,r in enumerate(axes):
            nx,ny = self.N[e]
            for _ in range(self.j[e]+int(r==2)):
                row = [merge((1,multiply(row[j-1],nx) if j else {}),
                             (1,multiply(row[j],ny) if j<len(row) else {}))
                       for j in range(min(p+1,len(row)+1))]
        return merge((factorial(p)*factorial(q),row[p]))

    def forms(self,x,y):
        n = self.E+len(x)-1
        forms = [(gaps(x,i,j,self.E,self.size),gaps(y,i,j,n,self.size)) for i,j in self.edges]
        pivot_rows = [self.row(i,j,axis) for axis,order in enumerate((x,y))
                      for j,i in zip(order,order[1:])]
        return forms,pivot_rows

    def density(self,forms,pivot):
        numerator = []
        for sign,axes in self.wedge_terms(pivot):
            parts = [forms[e][j] for e,j in enumerate(axes) if j!=2]
            numerator.append((sign,multiply(self.wick(axes),*parts)))
        times = unit(self.size,[i for i,p in enumerate(self.j) for _ in range(p+1)])
        return multiply(times,merge(*numerator))

    def charts(self):
        for x,y in self.ordering_pairs():
            forms,pivot_rows = self.forms(x,y)
            H = merge(*[(1,multiply(t,q,q)) for t,row in zip(self.times,forms) for q in row])
            for k,pivot in enumerate(pivot_rows):
                g = self.E+k
                num = self.density(forms,pivot)
                if not num:
                    continue
                for t in range(self.E):
                    def norm(poly):
                        return merge(*[(v,{w[:t]+w[t+1:g]+w[g+1:]:1}) for w,v in poly.items()])
                    yield norm(num),norm(self.U),unit(self.size-2,[]),norm(H),{}

    def enclose(self,depth,degree):
        """Bounds after removing (2*pi)^(-E), before color and automorphisms."""
        if self.zero:
            return Q(0),Q(0)
        low = high = Q(0)
        d = self.size-2
        for chart in self.charts():
            for box in product(range(depth+1),repeat=d):
                a,b = finite_box(chart,self.powers,Q(0),box,degree)
                low,high = low+a,high+b
            outside = Q(2**(self.v*self.powers[0]+3*self.E),2**d)*shell_tail(d,depth)
            low += outside*sum(min(0,v) for v in chart[0].values())
            high += outside*sum(max(0,v) for v in chart[0].values())
        return tuple(sorted((self.scale*low,self.scale*high)))


# Closed integration on the decorated three-vertex chain.
import sympy as sy


@cache
def simplex(a,b,c):
    """Integral of alpha^a beta^b gamma^c divided by weighted variance."""
    pi = sy.pi
    x,t = sy.symbols('x t')
    P = sy.Poly(sum(sy.Rational((-1)**i*comb(a+c,i),2*b+2*i+1)*(1-x)**(b+i)
                    for i in range(a+c+1)),x)
    V = sy.Poly(t**a*(1-t)**c+t**c*(1-t)**a,t)
    angular = pi**2*factorial(2*a)*factorial(2*c)/(4**(a+c+1)*factorial(a)*factorial(c)*factorial(a+c))
    out = 4*P.eval(0)*angular
    for (i,),u in P.terms():
        for (j,),v in V.terms():
            m = (pi**2/6-sy.harmonic(i,2) if i==j else
                 (sy.harmonic(i)-sy.harmonic(j))/(i-j))
            out -= u*v*m
    return sy.expand(out)


def chain(word,jets,tests):
    """Line word in c,d,e. Jets in vertex order c,d,e. Tests in order X,Y."""
    assert sorted(word)==list('cde') and min(tests)>0 and sum(tests)==sum(jets)+2
    jc,jd,je = jets
    p,q = tests
    total = sy.S(0)
    for l in range(min(jc,p-1)+1):
        for r in range(min(je,q-1)+1):
            x,y = jc-l,je-r
            w = dict(c=x,d=jd+1,e=y)
            total += (factorial(jc)*factorial(je)*factorial(x+jd+y)
                      *simplex(*(w[key] for key in word))/(16*sy.pi**2*factorial(x)*factorial(y)))
    return sy.expand(total)



@cache
def cores(v):
    """Unlabelled connected internal graphs. Radial exterior bound on bulk subsets."""
    import networkx as nx
    if v==1:
        return [nx.empty_graph(1)]
    rows = {}
    for old in cores(v-1):
        allowed = [i for i in old if old.degree(i)<3]
        for d in range(1,min(3,len(allowed))+1):
            if 2*(old.number_of_edges()+d)>3*v-4:
                continue
            for part in combinations(allowed,d):
                graph = old.copy()
                graph.add_edges_from((i,v-1) for i in part)
                # Only subsets containing the new vertex require inspection.
                if any(2*sum(graph.has_edge(i,j) for i,j in combinations(g+(v-1,),2))
                       >3*(w+1)-4 for w in range(1,v-1)
                       for g in combinations(range(v-1),w)):
                    continue
                deg = tuple(sorted(k for _,k in graph.degree()))
                candidates = rows.setdefault(deg,[])
                if not any(nx.vf2pp_is_isomorphic(graph,t) for t in candidates):
                    candidates.append(graph)
    return sum(rows.values(),[])


def representatives(h):
    """Yield (Wilson edge list, triples, stabilizer order) once per two-input link."""
    import networkx as nx
    for v in range(h+1,2*h+1):
        l = 2*h+2-v
        for graph in cores(v):
            edges = sorted(graph.edges())
            if len(edges)!=v+h-l:
                continue
            automorphisms = list(nx.vf2pp_all_isomorphisms(graph,graph))
            for a,b in permutations(range(v),2):
                defect = [3-graph.degree(i)-int(i in (a,b)) for i in graph]
                if min(defect)<0 or max(defect)>1:
                    continue
                attachments = tuple(i for i,d in enumerate(defect) if d)
                assert len(attachments)==l
                if any((p[a],p[b])<(a,b) for p in automorphisms):
                    continue
                stabilizer = [p for p in automorphisms if p[a]==a and p[b]==b]
                triples = [[] for _ in range(v)]
                for label,i in enumerate(attachments):
                    triples[i].append(label)
                for label,(i,j) in enumerate(edges,l):
                    triples[i].append(label)
                    triples[j].append(label)
                triples[a].append('X')
                triples[b].append('Y')
                triples = tuple(map(tuple,triples))
                for order in permutations(attachments):
                    renamings = [tuple(p[i] for i in order) for p in stabilizer]
                    if order!=min(renamings):
                        continue
                    line = tuple(attachments.index(i) for i in order)
                    # The tests at the bulk flags are kept distinct and ordered.
                    # Repeated line attachments are absent by the degree bound.
                    yield line,triples,renamings.count(order)


def color(line,triples,power=1,sign=1):
    """One scalar entry at X=E12,Y=E21, divided by the represented bracket there.

    Returns a polynomial in matrix rank over Q. Slots are the two ordered tests
    and the line word. The inverse trace form has no scalar term at a bracket.
    """
    assert power>0 and sign in (-1,1)
    target = (0,)*power if sign==1 else (0,)+tuple(range(2,power+1))
    labels = list(line)+[e for vertex in triples for e in vertex]
    count = power+1 if sign==-1 else 2
    used = {'X':(0,1),'Y':(1,0)}
    pairs = []
    fresh = count
    for edge in labels:
        if edge in used:
            pairs.append(used[edge])
        else:
            pairs.append((fresh,fresh+1))
            used[edge] = (fresh+1,fresh)
            fresh += 2

    def join(part,i,j):
        a,b = sorted((part[i],part[j]))
        if a!=b:
            part[:] = [a if k==b else k for k in part]

    result = defaultdict(int)
    for flips in product((0,1),repeat=len(triples)):
        choice = list(range(fresh))
        for i,flag in enumerate(flips):
            k = len(line)+3*i
            x,y,z = pairs[k:k+3]
            if flag:
                x,y = y,x
            join(choice,x[1],y[0])
            join(choice,y[1],z[0])
            join(choice,z[1],x[0])
        if choice[:count]!=list(range(count)):
            continue
        for slots in product(range(power),repeat=len(line)):
            partial = choice.copy()
            last = list(target)
            for slot,edge in zip(slots,pairs):
                join(partial,last[slot],edge[0])
                last[slot] = edge[1]
            inputs = [target] if sign==1 else permutations(target)
            for word in inputs:
                p = partial.copy()
                for i,j in zip(last,word):
                    join(p,i,j)
                if p[:count]!=list(range(count)):
                    continue
                result[len(set(p))-count] += (-1)**sum(flips)*parity(word)
    return {k:Q(v,power if sign==1 else 1) for k,v in result.items() if v}


def decorations(length,total):
    """Ordered even jet words summing to total."""
    if length==0:
        if total==0:
            yield ()
        return
    for i in range(0,total+1,2):
        for suffix in decorations(length-1,total-i):
            yield (i,)+suffix


def jet_terms(h,power=1,sign=1):
    """Finite description of e_h via the (1,h-1) split.

    Each yielded item gives the nonprincipal link and the polynomial multiplier.
    Evaluate that multiplier at N, multiply by the link, then by the product of
    the already known e_j for the Wilson slots. The coefficient h! is included.
    """
    assert h>=2 and h%2==0
    for h0 in range(2,h+1,2):
        for line,triples,aut in representatives(h0):
            mult = {k:v/(aut*factorial(h)) for k,v in color(line,triples,power,sign).items()}
            if mult:
                for jets in decorations(len(line),h-h0):
                    link = Link(line,triples,jets,(1,h-1))
                    if not link.zero:
                        yield link,mult
def closed_test():
    A,N = sy.symbols('A N')
    e2 = N**2/144+N**2/(48*sy.pi**2)+A/24
    rows = {}
    for p in (1,2,3):
        terms = {}
        for w in ('cde','dce','ced'):
            terms[w] = []
            for position in range(3):
                jets = [2*int(k==position) for k in range(3)]
                value = chain(w,jets,(p,4-p))
                assert value==chain(w[::-1],jets,(p,4-p))
                terms[w].append(value)
        result = (N**2+2*A)*sum(terms['cde'])+2*A*(sum(terms['dce'])+sum(terms['ced']))
        rows[p] = {w:[str(v) for v in terms[w]] for w in terms}
        rows[p]['insertion_multiplier'] = str(sy.expand(result))
        if p==1:
            first = result
        elif p==2:
            second = result
        else:
            assert sy.expand(result-first)==0
    expected = N**2/180+N**2/(96*sy.pi**2)+A/30
    assert sy.expand(4*e2+second-first-expected)==0
    middle = chain('cde',(0,0,0),(1,1))
    outer = chain('dce',(0,0,0),(1,1))
    assert sy.expand((N**2+2*A)*middle+4*A*outer-2*e2)==0
    return rows


def check_gauges():
    # Compare the complete normalized horizontal polynomials, after multiplication
    # by the other gauge's gap. Both share every test covariance and heat monomial.
    count = nonzero = 0
    for test in [(1,1),(1,3),(2,2)]:
        for line in [(0,1,2),(1,2,0),(2,0,1)]:
            g = Link(line,(('X',0,3),(3,1,4),('Y',2,4)),(sum(test)-2,0,0),test)
            x = (3,0,1,4,2,5)
            y = (4,-1,3,5)
            rows,deriv = g.forms(x,y)
            span = g.density(rows,g.row(g.l-1,0,0))
            W = gaps(x,g.l-1,0,g.E,g.size)
            for index,d in enumerate(deriv):
                left = multiply(span,unit(g.size,[g.E+index]))
                right = multiply(g.density(rows,d),W)
                assert left==right and left
                count += 1
                nonzero += len(left)
    return dict(max_gap_vs_span=count,compared_nonzero_coefficients=nonzero)


def check_census():
    # Small complete unlabelled graph lists and a color check on the three chain pairs.
    table = {}
    for h in range(1,5):
        stats = {}
        for w,t,aut in representatives(h):
            v = len(t)
            counts = stats.setdefault(v,[0]*5)
            counts[0] += 1
            counts[1] += int(aut==2)
            assert aut in (1,2)
            if len(w)==2:
                counts[2] += 1
            elif Link(w,t).zero:
                counts[3] += 1
            elif color(w,t):
                counts[4] += 1
        table[h] = stats
    assert sum(k[0] for k in table[4].values())==681
    assert sum(k[4] for k in table[4].values())==574
    pairs = 0
    for power in (1,2,3):
        for sign in (-1,1):
            for line in ((0,1,2),(1,0,2),(0,2,1)):
                triple = (('X',0,3),(3,1,4),('Y',2,4))
                first = color(line,triple,power,sign)
                second = color(line[::-1],triple,power,sign)
                N = sy.Symbol('N')
                test = sum(sy.Rational(v)*N**k for row in (first,second) for k,v in row.items())
                assert sy.expand(test-2*(power**2+sign*(power-1)*N)
                                 -int(line[1]==1)*N**2)==0
                pairs += 1
    return dict(columns=['representatives','stabilizer_two','two_slots',
                         'remaining_radial_or_connected_zeros','remaining_nonzero_color_entry'],
                by_order_and_bulk_count=table,checked_paired_colors=pairs)


def replay():
    return dict(insertion=closed_test(),gauges=check_gauges(),census=check_census())


if __name__=='__main__':
    import json
    print(json.dumps(replay(),indent=2))

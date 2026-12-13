"""Fixed-heat Ward densities. No numerical transcendental evaluation.

GaussianLink(triples) assumes line flags 0,...,l-1, consecutive internal
edge labels, and open tests X,Y. Heat weights are in increasing edge order.
At fourth order use state = link.at(heats), then state.chamber(word).
See gaussian.md for the projective heat measure and returned coefficients.
"""
from collections import defaultdict,Counter
from functools import cache
from fractions import Fraction as Q
from itertools import combinations,permutations
from math import factorial,prod
from hashlib import sha256
import json
from flint import fmpq_mat
from chamber import parity,incidence_det
import links


def inverse(rows,weights):
    """Precision determinant and full covariance in rational arithmetic."""
    n = len(rows[0])
    H = fmpq_mat([[str(sum(s*a[i]*a[j] for a,s in zip(rows,weights)))
                   for j in range(n)] for i in range(n)])
    return Q(str(H.det())),[[Q(str(v)) for v in row] for row in H.inv().tolist()]


class GaussianLink:
    def __init__(self,triples):
        self.triples = tuple(map(tuple,triples))
        labels = [k for row in triples for k in row]
        self.l = l = sum(labels.count(k)==1 for k in set(labels) if k not in ('X','Y'))
        self.v = v = len(triples)
        self.h = (v+l-2)//2
        self.e = e = self.h+v
        self.loops = self.h+1-l
        self.xroot = labels.index('X')//3
        self.yroot = labels.index('Y')//3
        flags = list(range(l))+labels
        owner = list(range(l))+[l+i//3 for i in range(len(labels))]
        pairs = [tuple(i for i,label in enumerate(flags) if label==a) for a in range(e)]
        self.edges = [(owner[i],owner[j]) for i,j in pairs]
        self.flag = parity([k for ij in pairs for k in ij]+[flags.index('X'),flags.index('Y')])
        self.adjacent = any(self.xroot+l in edge and self.yroot+l in edge for edge in self.edges)
        self.parallel = (self.neighbors(self.xroot)==self.neighbors(self.yroot))
        # Two exact square identities, in the deterministic link enumeration
        # only. These exclusions are for p=1 and appear in the e4 sums.
        self.square = self.triples in (
            ((4,5,6),(0,4,7),(5,8,'X'),(1,6,9),(2,7,'Y'),(3,8,9)),
            ((4,5,6),(0,4,7),(1,5,8),(2,6,9),(3,7,'Y'),(8,9,'X')))
        self.omit_first_split = self.adjacent or self.parallel or self.square
        self.dx = [[int(a==i)-int(b==i) for i in range(1,l+v)] for a,b in self.edges]
        self.dy = [row[l-1:] for row in self.dx]
        assert all(self.edges[k][0]==k and self.edges[k][1]>=l for k in range(l))
        self.choices = None

    def neighbors(self,r):
        return {b if a==r+self.l else a for a,b in self.edges if r+self.l in (a,b)}

    def exterior(self):
        """Determinants of the full partial form, using the spoke on Wilson slot zero."""
        v,l = self.v,self.l
        def row(i,j,axis):
            def slot(k):
                if k>=l:
                    return l+3*(k-l)+axis
                return k if axis==0 else None
            return [(slot(k),sign) for k,sign in [(i,1),(j,-1)] if slot(k) is not None]
        anchor = self.edges[0][1]
        heads = [[(0,1)],row(anchor,-1,1)]
        xyz = [[row(i,j,d) for d in range(3)] for i,j in self.edges]
        for W in combinations(range(l,self.e),self.loops):
            rest = tuple(i for i in range(1,self.e) if i not in W)
            for A in combinations(rest,self.h):
                B = tuple(i for i in rest if i not in A)
                r = heads+[xyz[0][0],row(anchor,-1,2)]
                for i,(dx,dy,db) in enumerate(xyz[1:],1):
                    r.extend((dy,db) if i in W else (dx,dy) if i in A else (dx,db))
                d = incidence_det(r)
                if d:
                    yield W,A,B,d

    def at(self,heats,jets=None,p=1):
        """Projective heat integrand after the y,z integrals, including signs.

        Transverse Wick factors enter poly. Multiply by common, sqrt(radicand)
        and pi^((1-v)/2). Longitudinal Gaussian expectations remain.
        """
        if self.choices is None:
            self.choices = list(self.exterior())
        if jets is None:
            jets = [0]*self.l
        jets = tuple(jets)
        J = sum(jets)
        q = self.h+J-p
        assert p>0 and q>0 and len(jets)==self.l and min(jets)>=0
        t = tuple(map(Q,heats))
        assert len(t)==self.e and min(t)>0
        xdet,C = inverse(self.dx,t)
        ydet,M = inverse(self.dy,t)
        H = [[sum(u*m for u,m in zip(row,col)) for col in M] for row in self.dy]
        K = [[sum(u*m for u,m in zip(row,col))/2 for col in H] for row in self.dy]

        @cache
        def real(B):
            if not B:
                return Q(1)
            return sum(K[B[0]][j]*real(B[1:i]+B[i+1:]) for i,j in enumerate(B) if i)

        @cache
        def spectral(A):
            coeff = [Q(1)]
            for i in A+tuple(r for r,j in enumerate(jets) for _ in range(j)):
                a,b = H[i][self.xroot],H[i][self.yroot]
                coeff = [a*(coeff[j-1] if j else 0)+b*(coeff[j] if j<len(coeff) else 0)
                         for j in range(min(p+1,len(coeff)+1))]
            return factorial(p)*factorial(q)*coeff[p]

        poly = defaultdict(Q)
        for W,A,B,d in self.choices:
            poly[W] += d*real(B)*spectral(A)
        common = self.flag*(-1)**(J+1)*Q(1,2**(self.v-1))*prod(t)*prod(t[i]**j for i,j in enumerate(jets))
        return State(self,C,common,1/(xdet*ydet**3),dict(poly))


def difference(i,j,n):
    return [int(i==r)-int(j==r) for r in range(1,n+1)]


class State:
    def __init__(self,graph,C,common,radicand,poly):
        self.graph = graph
        self.C = [[v/2 for v in row] for row in C]
        self.common,self.radicand,self.poly = common,radicand,poly

    def bilinear(self,a,b):
        return sum(self.C[i][j]*x*y for i,x in enumerate(a) if x
                   for j,y in enumerate(b) if y)

    def pair(self,i,j):
        return difference(j,i,len(self.C))

    def mean(self):
        assert self.graph.loops==2
        D = self.graph.dx
        return sum(v*self.bilinear(D[i],D[j]) for (i,j),v in self.poly.items())

    def linear(self,g):
        assert self.graph.loops==1
        return sum(v*self.bilinear(self.graph.dx[i],g) for (i,),v in self.poly.items())

    def chamber(self,word):
        """Return [(c,s,a,r)] meaning pi^-3 sum c sqrt(s) f_a(r).

        f_0=1, f_1=1/pi, f_2(r)=asin(sign(r)*sqrt(abs(r)))/pi.
        Covers the four-slot and three-slot bare order-four chambers.
        """
        assert self.graph.h==4 and sorted(word)==list(range(self.graph.l))
        gaps = [self.pair(i,j) for i,j in zip(word,word[1:])]
        C = [[self.bilinear(a,b) for b in gaps] for a in gaps]
        out = []
        def add(c,s,a=0,r=Q(0)):
            if c:
                assert s>0 and abs(r)<1
                out.append((c*self.common,s*self.radicand,a,r))
        if len(gaps)==3:
            for i,g in enumerate(gaps):
                j,k = [h for h in range(3) if h!=i]
                def conditional(u,v):
                    return C[u][v]-C[u][i]*C[i][v]/C[i][i]
                h = conditional(j,k)
                r = h*abs(h)/(conditional(j,j)*conditional(k,k))
                c = self.linear(g)
                add(c/4,1/(2*C[i][i]))
                if r:
                    add(c/2,1/(2*C[i][i]),2,r)
        else:
            assert len(gaps)==2
            v,w,b = C[0][0],C[1][1],C[0][1]
            det = v*w-b*b
            c = self.mean()
            add(c/4,Q(1))
            if b:
                add(c/2,Q(1),2,b*abs(b)/(v*w))
            D = self.graph.dx
            F = [[self.bilinear(e,g) for g in gaps] for e in D]
            val = 0
            for (i,j),weight in self.poly.items():
                ai,bi = F[i]
                aj,bj = F[j]
                val += weight*(ai*bj+aj*bi-b*(ai*aj/v+bi*bj/w))
            add(val/2,1/det,1)
        return out

    def power(self,weights):
        """Before multiplication by pi^-3, for a constant or linear sign word."""
        if self.graph.l==3:
            return [(self.common*self.mean()*weights[()],self.radicand)]
        assert self.graph.l==4
        return [(self.common*2*c*self.linear(g),self.radicand/(2*self.bilinear(g,g)))
                for (i,j),c in weights.items() if c for g in [self.pair(i,j)]]


def order_weights(graph):
    """Fourth-order [N^2 A] and [N(A-1)] from alternating matrix colors.

    Each output is a constant or a sum over signed differences t_j-t_i.
    A graph symmetry divisor is not included here.
    """
    from degree import polynomial,alternated,m,N
    assert graph.h==4 and graph.l in (3,4)
    values = {}
    for word in permutations(range(graph.l)):
        poly = polynomial(alternated(word,graph.triples))
        assert poly.coeff(m,4)==0
        values[word] = (Q(poly.coeff(m,2).coeff(N,2)),Q(poly.coeff(m,2).coeff(N,1)))
    orders = []
    for k in range(2):
        if graph.l==3:
            assert len({v[k] for v in values.values()})==1
            weights = {():next(iter(values.values()))[k]}
        else:
            weights = {}
            for i,j in combinations(range(graph.l),2):
                tail = tuple(h for h in range(graph.l) if h not in (i,j))
                weights[i,j] = (values[i,j,*tail][k]-values[j,i,*tail][k])/2
            for w,pair in values.items():
                assert sum(c*(1 if w.index(i)<w.index(j) else -1)
                           for (i,j),c in weights.items())==pair[k]
        orders.append(weights)
    return orders


def shapes():
    table = {}
    for i,(w,t,aut) in enumerate(links.representatives(4)):
        if len(w) not in (3,4) or links.Link(w,t).zero:
            continue
        assert aut==1
        table.setdefault(t,[]).append((i,w))
    return table


def scalar_terms():
    """Yield (shape index, graph, chamber, polynomial color divided by 24).

    Covers all remaining bare e4 terms at split (1,3) on symmetric powers.
    Replace N by -N in the polynomial for exterior powers.
    """
    from degree import polynomial,alternated
    for t,rows in shapes().items():
        g = GaussianLink(t)
        if g.omit_first_split:
            continue
        for i,w in rows:
            c = polynomial(alternated(w,t))
            if c:
                yield i,g,w,c/24


def leading_terms():
    """Yield (shape, graph, weights with 1/24 and symmetry in both channels)."""
    for t,rows in shapes().items():
        g = GaussianLink(t)
        if g.omit_first_split:
            continue
        mult = Q(len(rows),24*factorial(g.l))
        weights = [{k:v*mult for k,v in ws.items()} for ws in order_weights(g)]
        if any(any(row.values()) for row in weights):
            yield rows[0][0],g,weights


def sample(e,k=0):
    return [(i+1)**3+9*i+1 if not k else i*i+7*i+5 for i in range(e)]


def check_chains():
    # Compare full transverse Wick contractions against the angular sign theorem.
    stats = Counter()
    for v in (3,5,7):
        b = list(range(v,2*v-1))
        t = [('X',0,b[0])]+[(b[i-1],i,b[i]) for i in range(1,v-1)]+[('Y',v-1,b[-1])]
        g = GaussianLink(t)
        for i in range(v):
            jets = [2*int(r==i) for r in range(v)]
            for p in range(1,v+1):
                st = g.at(sample(g.e),jets,p)
                val = st.common*st.poly.get((),0)
                expected = (-1)**(v//2+1) if min(p,v+1-p)>=v//2 else 0
                assert (val>0)-(val<0)==expected
                stats['nonzero' if val else 'zero'] += 1
    return dict(stats)


def replay():
    from degree import polynomial,alternated,m
    counts = Counter()
    receipts = {}
    digest = sha256()
    for t,rows in shapes().items():
        i = rows[0][0]
        g = GaussianLink(t)
        counts['shapes'] += 1
        counts['representatives'] += len(rows)
        counts['all_orders'] += factorial(g.l)
        counts['adjacent'] += len(rows)*g.adjacent
        counts['parallel'] += len(rows)*g.parallel
        counts['square'] += len(rows)*g.square
        weights = order_weights(g)
        states = [g.at(sample(g.e,k)) for k in (0,1)]
        nonzero = 0
        for j,w in rows:
            value = polynomial(alternated(w,t))
            nonzero_col = bool(value)
            defining_raw = bool(links.color(w,t))
            defining_alt = bool(value.subs(m,1))
            charge = []
            for st in states:
                terms = st.chamber(w)
                charge.append(bool(terms))
                digest.update(f'{i},{w},{terms}\n'.encode())
            if g.omit_first_split:
                assert not any(charge)
            if any(charge):
                counts['nonempty_chamber_data'] += 1
                nonzero += 1
            for name,present in [('all',True),('alternating',nonzero_col),
                                 ('defining_raw',defining_raw),('defining_alternating',defining_alt)]:
                if present:
                    counts[name] += 1
                    if not g.adjacent and not g.parallel:
                        counts[name+'_after_pairs'] += 1
                    if any(charge):
                        counts[name+'_with_sample'] += 1
        assert nonzero in (0,len(rows))
        assert bool(nonzero)==(not g.omit_first_split)
        if g.square:
            for jets in [(0,1,2,3),(2,0,0,0)]:
                decorated = g.at(sample(g.e),jets)
                assert not any(decorated.chamber(w) for j,w in rows)
        if not g.omit_first_split and i in (120,408):
            scaled = g.at([3*t for t in sample(g.e)])
            for j,w in rows:
                val = states[0].chamber(w)
                more = scaled.chamber(w)
                assert len(val)==len(more)
                for (c,s,a,r),(d,t,b,u) in zip(val,more):
                    assert a==b and r==u and c*d>0
                    assert c*c*s==d*d*t*3**(2*g.e)
                    counts['homogeneity_checks'] += 1
        for k,ws in enumerate(weights):
            pairs = states[0].power(ws)
            if any(c for c,r in pairs):
                counts['nonempty_algebraic_shapes_'+str(k)] += 1
            digest.update(f'{i},{k},{pairs}\n'.encode())
        receipts[i] = dict(square=g.square,bulk=g.v,orbits=len(rows),adjacent=g.adjacent,parallel=g.parallel,
                           exterior=len(g.choices),sample_nonempty=nonzero,
                           signed_weights=[{''.join(map(str,a)) if a else 'one':str(v)
                                            for a,v in row.items() if v} for row in weights])
    assert counts['representatives']==456 and counts['defining_raw']==454
    assert counts['nonempty_chamber_data']==363 and counts['alternating_with_sample']==335
    return dict(counts=dict(counts),path_sign_controls=check_chains(),
                sample_digest=digest.hexdigest(),shapes=receipts)


if __name__=='__main__':
    print(json.dumps(replay(),indent=2))

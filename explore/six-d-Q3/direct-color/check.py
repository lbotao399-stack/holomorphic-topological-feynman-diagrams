"""Exhaust the six-input eight-output trivalent color tensors of the order-five square."""
from collections import Counter
from fractions import Fraction
from functools import lru_cache
from hashlib import sha256
from itertools import combinations, product
from math import factorial, prod
from pathlib import Path
import json
import sys

import sympy as sp

HERE = Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent))
from rooted_trees import graphs
from wick_weights import wick_sign, automorphisms


def require(flag, context):
    if not flag:
        raise ArithmeticError(context)


def parity(first, last):
    pos = {x:i for i,x in enumerate(last)}
    require(len(first)==len(pos)==len(last) and set(first)==set(last), 'word mismatch')
    return (-1)**sum(pos[x]>pos[y] for i,x in enumerate(first) for y in first[i+1:])


class Ordered:
    """One factor with derivative and output leaves, including both classical outputs."""
    def __init__(self,n,index,edges):
        self.name = f'G{n}.{index}' if n else 'Q0'
        self.n = n
        root = 2*n+1
        self.sym = automorphisms(edges, root) if n else 2
        self.internal = [(u,v) for u,v in edges if v != root]
        self.inputs = [u for u,v in edges if v == root]
        self.outputs = []
        self.word = []
        for v in range(root):
            tails = [i for i,(a,b) in enumerate(edges) if a==v]
            heads = [i for i,(a,b) in enumerate(edges) if b==v]
            self.word += [(n,i,1) for i in heads]
            for _ in range(3-len(tails)-len(heads)):
                self.word.append((n,'s',len(self.outputs)))
                self.outputs.append(v)
            self.word += [(n,i,0) for i in tails]
        self.s = [(n,'s',j) for j in range(len(self.outputs))]
        self.d = [(n,i,0) for i,(_,v) in enumerate(edges) if v == root]
        self.pairs = [(n,i,j) for i,(_,v) in enumerate(edges) if v != root for j in (0,1)]
        self.sign = parity(self.word,self.pairs+self.s+self.d)
        require(self.sign==wick_sign(edges,root), self.name)


def connected(inner,outer,k,j):
    """Glue a specified output k to the original outer spoke j."""
    shift = 2*inner.n+1
    adj = [set() for _ in range(12)]
    for u,v in inner.internal + [(u+shift,v+shift) for u,v in outer.internal] + [
            (outer.inputs[j]+shift,inner.outputs[k])]:
        adj[u].add(v)
        adj[v].add(u)
    d = Counter(inner.inputs+[u+shift for i,u in enumerate(outer.inputs) if i!=j])
    return [(d[u],3-d[u]-len(adj[u]),adj[u]) for u in range(12)]


def describe(tree):
    """Minimal rooted word, vertex axis symmetries and attached slot permutations."""
    @lru_cache(None)
    def rooted(v,parent):
        d,s,adj = tree[v]
        branches = [rooted(u,v) for u in adj if u!=parent]
        words = sorted(w for w,m in branches)
        mult = factorial(d)*factorial(s)*prod(m for w,m in branches)
        mult *= prod(factorial(m) for m in Counter(words).values())
        word = '('+'d'*d+'s'*s+''.join(words)+')'
        return word,mult
    roots = [rooted(v,-1) for v in range(len(tree))]
    key,mult = min(roots)
    result = key,mult*roots.count((key,mult))
    rooted.cache_clear()
    return result


def cuts(tree):
    """Return the largest excess on each endpoint's side, anchored at that endpoint."""
    @lru_cache(None)
    def weight(v,parent):
        d,s,adj = tree[v]
        return 2*d-1+sum(max(0,weight(u,v)) for u in adj if u!=parent)
    result = []
    for v,(d,s,adj) in enumerate(tree):
        require(d+s+len(adj)==3 and weight(v,-1)<=1, 'inactive tree')
        for u in adj:
            if u<v:
                result.append((u,v,weight(u,v),weight(v,u)))
    weight.cache_clear()
    return result


def collapse(tree,u,v):
    def destination(x):
        return u if x==v else x-int(x>v)
    data = []
    for k,(d,s,adj) in enumerate(tree):
        if k!=v:
            if k==u:
                d += tree[v][0]
                s += tree[v][1]
                adj = (adj | tree[v][2]) - {u,v}
            data.append((d,s,{destination(x) for x in adj}))
    return data


def resolutions(tree):
    """Resolve all three unordered pairings at the unique four-valent vertex."""
    k, = (v for v,(d,s,adj) in enumerate(tree) if d+s+len(adj)==4)
    d,s,adj = tree[k]
    flags = ['d']*d+['s']*s+sorted(adj)
    other = len(tree)
    for j in (1,2,3):
        data = [(x,y,set(neighbors)) for x,y,neighbors in tree]
        for a,b,group in ((k,other,[flags[0],flags[j]]),
                          (other,k,[flags[i] for i in range(1,4) if i!=j])):
            subset = {u for u in group if isinstance(u,int)}
            if a==other:
                for u in subset:
                    data[u][2].remove(k)
                    data[u][2].add(other)
                data.append((group.count('d'),group.count('s'),subset|{b}))
            else:
                data[a] = group.count('d'),group.count('s'),subset|{b}
        yield describe(data)[0]


def digest(data):
    serial = json.dumps(data,sort_keys=True,separators=(',',':'))
    return sha256(serial.encode()).hexdigest()


def audit():
    operators = [[Ordered(n,i,e) for i,e in enumerate(graphs(n),1)] for n in range(6)]
    require([len(xs) for xs in operators]==[1,1,2,5,15,49],'rooted census')
    labels = factorial(6)*factorial(8)
    full,joined = {},Counter()
    bridges = []
    for b in range(6):
        a = 5-b
        values = []
        for inner,outer in product(operators[b],operators[a]):
            words = inner.word+outer.word
            weight = Fraction(labels,inner.sym*outer.sym)
            keys = []
            for k,j in product(range(b+2),range(a+1)):
                d,s = outer.d[j],inner.s[k]
                residual = [v for v in inner.s+outer.s+inner.d+outer.d if v not in (d,s)]
                glue = parity(words,inner.pairs+outer.pairs+[d,s]+residual)
                composed = parity(outer.s+outer.d+inner.s+inner.d,[d,s]+residual)
                require(composed==(-1)**(a*b+j+k), 'one-hit permutation')
                require(glue==-composed*inner.sign*outer.sign, 'Wick sign')
                tree = connected(inner,outer,k,j)
                key,sym = describe(tree)
                full[key] = tree,sym
                joined[key] += weight
                keys.append(key)
            values.append([outer.name,inner.name,len(keys),int(weight*len(keys)),digest(keys)])
        bridges.append(dict(inner=b,pairs=len(values),cuts=sum(v[2] for v in values),
                            labelled=sum(v[3] for v in values),sha256=digest(values)))
    merged,incidence = {},Counter()
    cubic_count = 0
    for key,(tree,sym) in full.items():
        number,remainder = divmod(labels,sym)
        require(not remainder, 'cubic symmetry')
        cubic_count += number
        nested = 0
        for u,v,x,y in cuts(tree):
            if x+y:
                require(x+y==1,'invalid branch excess')
            else:
                if x:
                    require({x,y}=={-1,1},'nested cut')
                    nested += 1
                reduced = collapse(tree,u,v)
                q,symmetry = describe(reduced)
                merged[q] = reduced,symmetry
                incidence[q,key] += number
        require(nested and joined[key]==nested*number, 'nested multiplicity')
    reverse = Counter()
    quartic_count = 0
    for q,(tree,sym) in merged.items():
        number,remainder = divmod(labels,sym)
        require(not remainder, 'quartic symmetry')
        quartic_count += number
        for key in resolutions(tree):
            require(key in full,'missing resolution')
            reverse[q,key] += number
    require(incidence==reverse, 'Jacobi orbit mismatch')
    require(sum(incidence.values())==3*quartic_count, 'Jacobi multiplicity')
    return dict(bridges=bridges, total_pairs=sum(b['pairs'] for b in bridges),
                total_cuts=sum(b['cuts'] for b in bridges),
                labelled_nested=int(sum(joined.values())),
                active_cubic_shapes=len(full), labelled_cubic=cubic_count,
                active_quartic_shapes=len(merged), labelled_quartic=quartic_count,
                resolution_classes=len(incidence), labelled_resolutions=sum(incidence.values()),
                incidence_sha256=digest(sorted((a,b,m) for (a,b),m in incidence.items())))


def lie_basis(kind,size):
    """Defining compact matrices and the full four-index Jacobi identity."""
    unitary = kind=='su'
    mats = []
    for i,j in combinations(range(size),2):
        r = sp.zeros(size)
        r[i,j],r[j,i] = 1,-1
        mats.append(r)
        if unitary:
            h = sp.zeros(size)
            h[i,j] = h[j,i] = sp.I
            mats.append(h)
    if unitary:
        for j in range(1,size):
            mats.append(sp.I*sp.diag(*([1]*j+[-j]+[0]*(size-1-j))))
        if size==2:
            mats = [m/2 for m in mats]
    dim = size**2-1 if unitary else size*(size-1)//2
    require(len(mats)==dim, 'dimension')
    for m in mats:
        require(m.adjoint()==-m and sp.trace(m)==0, 'compact matrix')
    def pair(a,b):
        return (-2 if unitary else -sp.Rational(1,2))*sp.trace(a*b)
    metric = sp.Matrix([[pair(a,b) for b in mats] for a in mats])
    diag = tuple(metric.diagonal())
    require(metric==sp.diag(*diag) and all(x>0 for x in diag), 'metric')
    f = {}
    ids = range(dim)
    for a,b in product(ids,repeat=2):
        bracket = mats[a]*mats[b]-mats[b]*mats[a]
        direct = sp.zeros(size)
        for c in ids:
            f[a,b,c] = pair(bracket,mats[c])
            direct += mats[c]*(f[a,b,c]/diag[c])
        require(direct==bracket,'basis completeness')
    for a,b,c in product(ids,repeat=3):
        require(f[a,b,c]==f[b,c,a]==-f[b,a,c], 'alternating vertex')
    links = {}
    for a,b,c,d in product(ids,repeat=4):
        links[a,b,c,d] = sum(f[a,b,i]*f[i,c,d]/diag[i] for i in ids)
    active = nonzero = 0
    for a,b,c,d in product(ids,repeat=4):
        terms = links[a,b,c,d],links[b,c,a,d],links[c,a,b,d]
        require(sum(terms)==0, 'Jacobi')
        active += int(any(terms))
        nonzero += sum(map(bool,terms))
    require(active and nonzero, 'vacuous basis')
    return dict(dimension=dim, gram_diagonal=list(map(str,diag)),
                brackets=dim**2, nonzero_f=sum(map(bool,f.values())),
                jacobi=dim**4, nontrivial_jacobi=active, nonzero_resolutions=nonzero,
                tensor_sha256=digest(list(map(str,f.values()))))


def run():
    result = audit()
    result['physical_bases'] = {k+str(n):lie_basis(k,n) for k,n in
                                (('so',5),('su',3),('su',2))}
    return result


if __name__ == '__main__':
    print(json.dumps(run(),indent=2))

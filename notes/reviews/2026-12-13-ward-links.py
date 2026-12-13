"""Independent signed chain moments and labelled two-input Ward inventory."""
from collections import Counter
from fractions import Fraction as Q
from functools import cache
from hashlib import sha256
from itertools import combinations, permutations
from math import comb, factorial as fac
from pathlib import Path
import json
import sys

import sympy as sy


@cache
def harmonic(n,r=1):
    return sum((Q(1,i**r) for i in range(1,n+1)),Q(0))


@cache
def sine(n):
    """sin((n+1)2φ)/sin(2φ) as a polynomial in sin²φ."""
    if n==0:
        return (1,)
    p,q = sine(n-1),sine(n-2) if n>1 else ()
    out = [0]*(n+1)
    for i,a in enumerate(p):
        out[i] += 2*a
        out[i+1] -= 4*a
    for i,a in enumerate(q):
        out[i] -= a
    return tuple(out)


@cache
def nonconstant(n,b,k):
    value = Q(0)
    for l,v in enumerate(sine(k-1)):
        for j in range(b+1):
            r = n-l+j
            assert r>=1
            moment = harmonic(r)/r-sum(Q(1,m*(m+r)) for m in range(1,l+1))
            value -= Q(4*v*(-1)**j*comb(b,j),k)*moment
    return value


@cache
def simplex(a,b,c):
    n = a+c
    def mode(k):
        total = sum((-1)**(i+a)*comb(2*a,i)*comb(2*c,n+k-i)
                    for i in range(2*a+1) if 0<=n+k-i<=2*c)
        return Q(total,4**n)
    u = v = Q(0)
    for i in range(n+1):
        w = Q(8*(-1)**i*comb(n,i),2*b+2*i+1)*mode(0)
        u += w*harmonic(b+i,2)/4
        v += w/12
    for k in range(2,n+1,2):
        u += mode(k)*nonconstant(n,b,k)
    return u,v


def chain(word,jets,tests):
    i,j,r = jets
    p,q = tests
    u = v = Q(0)
    for k in range(min(p,i+1)):
        for l in range(min(q,r+1)):
            d = (i-k,j+1,r-l)
            w = Q(fac(i)*fac(r)*fac(sum(d)-1),16*fac(i-k)*fac(r-l))
            x,y = simplex(*(d[z] for z in word))
            u += w*x
            v += w*y
    return u,v


def graphs(deg,i=0,edges=()):
    if i==len(deg):
        yield edges
        return
    for nbrs in combinations([j for j in range(i+1,len(deg)) if deg[j]],deg[i]):
        d = list(deg)
        for j in nbrs:
            d[j] -= 1
        yield from graphs(d,i+1,edges+tuple((i,j) for j in nbrs))


def count(h):
    result = Counter()
    counts = {}
    for v in range(h+1,2*h+1):
        w = 2*h+2-v
        seen = set()
        target = set(range(v))
        masks = [(s,(3*s.bit_count()-4)//2) for s in range(1<<v) if s.bit_count()>=2]
        for attachments in permutations(range(v),w):
            # X and Y occupy 0 and 1. Give other occupied vertices their
            # canonical names in the order in which they meet the line.
            end = tuple(i for i in attachments if i>=2)
            if end!=tuple(range(2,2+len(end))):
                continue
            d = tuple(3-int(i<2)-int(i in attachments) for i in range(v))
            if d in seen:
                result.update(counts[d])
                continue
            seen.add(d)
            counts[d] = Counter()
            size = 2+len(end)
            residual = [tuple(range(size))+q for q in permutations(range(size,v))]
            marked = set()
            for edges in graphs(d):
                if edges in marked:
                    continue
                orbit = {tuple(sorted((min(q[i],q[j]),max(q[i],q[j])) for i,j in edges))
                         for q in residual}
                marked.update(orbit)
                reached = {0}
                for _ in range(v):
                    for i,j in edges:
                        if i in reached or j in reached:
                            reached.update((i,j))
                if reached!=target:
                    continue
                pairs = [1<<i | 1<<j for i,j in edges]
                if any(sum((r&s)==r for r in pairs)>bound for s,bound in masks):
                    continue
                counts[d][w,len(residual)//len(orbit)] += 1
            result.update(counts[d])
    return result




def moments_check(links):
    data = []
    for total in range(11):
        for a in range(total+1):
            for b in range(total-a+1):
                c = total-a-b
                u,v = simplex(a,b,c)
                assert sy.expand(u+sy.pi**2*v-links.simplex(a,b,c))==0
                gamma = lambda n: Q(fac(2*n),4**n*fac(n))
                assert 3*v*gamma(total+1)==gamma(a)*gamma(b)*gamma(c)
                x,y = simplex(b,a,c)
                z,t = simplex(a,c,b)
                assert x+z+u==0 and y==t==v
                assert (u>x)-(u<x)==(b>a)-(b<a)
                data.append((a,b,c,str(u),str(v)))
    return dict(monoms=len(data),digest=sha256(str(data).encode()).hexdigest())


def words_check(links):
    data = []
    at_four = Counter()
    for total in range(5):
        for i in range(total+1):
            for j in range(total-i+1):
                jets = (i,j,total-i-j)
                for p in range(1,total+2):
                    tests = (p,total+2-p)
                    for word in permutations(range(3)):
                        u,v = chain(word,jets,tests)
                        raw = ''.join('cde'[x] for x in word)
                        assert sy.expand(v+u/sy.pi**2-links.chain(raw,jets,tests))==0
                        assert (u,v)==chain(word[::-1],jets,tests)
                        if total==2 and 2 in jets:
                            at_four[p,word[1],0] += u
                            at_four[p,word[1],1] += v
                        data.append((raw,jets,tests,str(u),str(v)))
    n,A = sy.symbols('N A')
    result = {}
    for p in (1,2,3):
        # These sums include both reflected orientations.
        parts = [at_four[p,m,1]+at_four[p,m,0]/sy.pi**2 for m in range(3)]
        result[p] = sy.expand(n**2*parts[1]/2+A*sum(parts))
    e = n**2/144+n**2/(48*sy.pi**2)+A/24
    assert result[1]==result[3]
    assert sy.expand(4*e+result[2]-result[1]-(n**2/180+n**2/(96*sy.pi**2)+A/30))==0
    return dict(word_count=len(data),digest=sha256(str(data).encode()).hexdigest(),
                single_order_two_jet={str(k):str(v) for k,v in result.items()})


def two_slot_check(line,triples):
    """Wick cancellation with nonzero mean via direct complementary minors."""
    from flint import fmpq_mat as Mat, fmpq
    v = len(triples)
    edges = []
    for e in sorted(set(sum(triples,()))-{'X','Y'}):
        ends = [i for i,t in enumerate(triples) if e in t]
        if e in line:
            ends.append(v+line.index(e))
        edges.append(tuple(ends))
    col = len(edges)
    D = Mat([[int(i==k)-int(j==k) for k in range(v)] for i,j in edges])
    rows = D.tolist()
    T = Mat([[int(i==j)*(2*i+3) for i in range(col)] for j in range(col)])
    c = Mat([[int(i==v+1)-int(j==v+1)] for i,j in edges])
    K = D*(D.transpose()*T*D).inv()*D.transpose()
    h = c-K*T*c
    assert (h.transpose()*T*D) == Mat(1,v) and ((K-T.inv())*T*D) == Mat(col,v)

    @cache
    def moment(block,axis):
        if not block:
            return 1
        i,rest = block[0],block[1:]
        ans = h[i,0]*moment(rest,axis) if axis else 0
        for n,j in enumerate(rest):
            ans += K[i,j]*moment(rest[:n]+rest[n+1:],axis)/2
        return ans

    @cache
    def minor(chosen):
        groups = list(range(v))+[v,v]
        for n in chosen:
            i,j = edges[n]
            a,b = groups[i],groups[j]
            if a==b:
                return 0
            groups = [a if s==b else s for s in groups]
        return int(Mat([rows[i] for i in chosen]).det())

    count = summands = 0
    for A in combinations(range(col),v//2):
        M = tuple(e for e in range(col) if e not in A)
        if not minor(M):
            continue
        total = fmpq(0)
        for I in combinations(range(v),v//2):
            Y = tuple(M[i] for i in I)
            X = tuple(j for j in M if j not in Y)
            sign = (-1)**sum(I)*minor(A+Y)*minor(A+X)
            if sign:
                total += sign*moment(Y,0)*moment(X,1)
                summands += 1
        assert not total
        count += 1
    return count,summands


def census(links):
    totals = {}
    for h in range(1,5):
        expected = count(h)
        actual = Counter()
        choices = summands = 0
        for line,triples,order in links.representatives(h):
            actual[len(line),order] += 1
            if len(line)==2:
                n,m = two_slot_check(line,triples)
                choices += n
                summands += m
        assert actual==expected,(h,actual,expected)
        totals[h] = dict(counts=[[*k,v] for k,v in sorted(expected.items())],
                         two_slot_choices=choices,two_slot_summands=summands)
    return totals


if __name__=='__main__':
    root = Path(__file__).resolve().parents[2]
    sys.path.insert(0,str(root/"explore/line-defects/4d-cs-crossing/chambers"))
    import links
    print(json.dumps(dict(moments=moments_check(links),words=words_check(links),
                          census=census(links)),indent=2))

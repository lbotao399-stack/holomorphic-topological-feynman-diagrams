"""Transfer any polynomial of internal currents on a split parallel pair."""
from collections import defaultdict
from fractions import Fraction as F
from functools import cache
from hashlib import sha256
from itertools import combinations_with_replacement
from math import comb,prod
import json

import sympy as sp

from test_local import HERE, graphs
from calculate import vcore

u,w0,w1,y0,y1 = sp.symbols("u w0 w1 y0 y1")
variables = (u,w0,w1,y0,y1)


def require(ok, why):
    if not ok:
        raise ArithmeticError(why)


@cache
def letters(p,q):
    # Four ordered edge currents, with the coordinate changing fastest.
    den = p[0]*q[1]-p[1]*q[0]
    if not den:
        raise ValueError("Collinear charges have zero density on both sides")
    y, w = (y0,y1), (w0,w1)
    m = ((w0-y0)*q[1]-(w1-y1)*q[0])/den
    z = [u*w[i]-m*p[i] for i in range(2)]
    return tuple(sp.Poly(x,*variables,domain=sp.QQ) for i in range(4) for x in (
        [(z[a] if i<2 else y[a]-z[a])+((p if i<2 else q)[a] if i%2 else 0)
         for a in range(2)]))


@cache
def moment(first,n):
    return prod((F(first+2*r,6+2*r) for r in range(n)), start=F(1))


@cache
def original_poly(p,q,word):
    if not word:
        return sp.Poly(1,*variables,domain=sp.QQ)
    return original_poly(p,q,word[:-1])*letters(p,q)[word[-1]]


@cache
def transfer(p,q,word):
    """Return rational coefficients indexed by powers of D0,D1,Y0,Y1.

    Letter 2*e+a means coordinate a on original local edge e. D is the
    direct current on the target pair. Y is the sum of its two first
    currents. Use the same output before the two signed source exchanges.
    """
    out = defaultdict(F)
    for (j,a,b,c,d),value in original_poly(p,q,word).terms():
        out[a,b,c,d] += F(value)*moment(3,j)/moment(5,a+b)
    return {k:v for k,v in sorted(out.items()) if v}


def weights(nodes,split):
    # Integrate the Lagrange basis by unweighted arcsine moments.
    pol = u*(1-u) if split else u**2
    def arc(poly):
        return sum(F(v)*F(comb(2*j,j),4**j)
                   for (j,),v in sp.Poly(poly,u,domain=sp.QQ).terms())
    expected = F(1,8) if split else F(3,8)
    require(arc(pol)==expected, 'Share mass')
    return [arc(pol*prod((u-s)/(t-s) for s in nodes if s!=t))/expected for t in nodes]


def net(chains):
    return vcore.Net(14,[(a,b) for ch in chains for a,b in zip(ch,ch[1:])])


def check():
    samples = json.loads((HERE/'test_local.json').read_text())
    raw = [(2,1),(1,-1),(-1,3),(-2,-3)]
    nodes = tuple(F(i,6) for i in range(1,6))
    left,right = weights(nodes,True),weights(nodes,False)
    words = [w for d in range(5) for w in combinations_with_replacement(range(8),d)]
    checked, networks = 0, 0
    digest = sha256()
    for i,target,_ in samples["rows"]:
        src = graphs[i]['chains']
        # Test the first local move. Keep a second split pair in its original shape.
        j = next(j for j,(a,b) in enumerate(zip(src,graphs[target]['chains'])) if a!=b)
        k = sum(len(ch)-1 for ch in src[:j])
        a,b = src[j][1]-10,src[j+1][1]-10
        p,q = raw[a],raw[b]
        dst = src[:]
        dst[j:j+2] = graphs[target]['chains'][j:j+2]
        old,new = net(src),net(dst)
        for swap in (False,True):
            charges = raw[:]
            if swap:
                charges[a],charges[b] = q,p
            x,z = F(7,9),F(2,5)
            m,n = (z,x) if swap else (x,z)
            before,after = [],[]
            for share in nodes:
                r,s = 1/share,1/(1-share)
                t = [F((h*h+11*h+7)%19+1) for h in range(19)]
                t[k:k+4] = [(1-m)*r,m*r,(1-n)*s,n*s]
                A = old.currents(t, [(0,0)]*10+raw[:3])
                t[k:k+4] = [r,(1-x)*s,(x-z)*s,z*s]
                B = new.currents(t, [(0,0)]*10+charges[:3])
                require(A[:k]+A[k+4:]==B[:k]+B[k+4:], ('Outer currents',i))
                before.append(sum(A[k:k+4], []))
                after.append(B[k]+[v+w for v,w in zip(B[k],B[k+1])])
                networks += 2
            @cache
            def integrated(e):
                return sum(t*prod(v**n for v,n in zip(row,e))
                           for t,row in zip(right,after))
            for word in words:
                source = sum(t*prod(row[j] for j in word) for t,row in zip(left,before))
                image = transfer(p,q,word)
                require(all(sum(e)<=len(word) for e in image), 'Degree')
                result = sum(c*integrated(e) for e,c in image.items())
                require(source==result,(i,swap,word,source,result))
                digest.update(f"{i} {swap} {word} {result}\n".encode())
                checked += 1
    return dict(network_solves=networks, ordered_edge_coordinates=8, maximum_test_degree=4,
                commutative_words=len(words), cases=len(samples["rows"]), tail_orders=2,
                compared=checked, digest=digest.hexdigest())


if __name__=='__main__':
    print(json.dumps(check(),indent=2))

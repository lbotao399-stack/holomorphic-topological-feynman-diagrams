"""Stokes boundary of a binary single-valued word with arbitrary rational poles.

boundary(i,j,k,l,r,word) gives the normalized finite part of the integral of
d_z [z^i (z-1)^j b^k (b-1)^l (z-b)^(-r) P_word] with b = conjugate(z).
Delete the horizontal strip first at fixed puncture cutoffs. Take the
constant term in its width and then in the common circular parameter.
The output is a fresh graphical/mzv.py dictionary of rational coefficients.
"""
from collections import Counter
from fractions import Fraction
from functools import lru_cache
from math import comb
from operator import index
import os
from pathlib import Path
import sys

os.environ.setdefault("SV_WMAX","9")
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'graphical'))
import expand
import mzv
import sv


@lru_cache(None)
def _logfree(word):
    """Eliminate leading zero letters after taking the log^0 part of L_word."""
    if not word or word[0] == '1':
        return ((word, Fraction(1)),)
    # L_0 L_tail is the shuffle sum, and its log-free part is zero.
    tail = word[1:]
    k = len(word)-len(word.lstrip('0'))
    pieces = Counter()
    for i in range(k,len(word)):
        other = tail[:i]+'0'+tail[i:]
        for v,c in _logfree(other):
            pieces[v] -= c/k
    return tuple((v,c) for v,c in pieces.items() if c)


@lru_cache(None)
def _atom(name):
    """Singleton expansion. Lower case denotes reflection at 1-z."""
    atoms = {'X':{'0':1}, 'Y':{'1':1}, 'F':{'01':1,'10':-1},
             'G':{'010':1}, 'K':{'0100':1,'0010':-1}}
    out = Counter()
    for word,sign in atoms[name.upper()].items():
        if name.islower():
            for v,coeff in sv.trans_1mz(word).items():
                for label,c in coeff.items():
                    out[v,label] += sign*c
        else:
            out[word,()] += Fraction(sign)
    return tuple((w,m,c) for (w,m),c in out.items() if c)


@lru_cache(None)
def word_product(n,p,q,factor=''):
    """Return (word, zeta monomial, coefficient) triples for F^n X^p Y^q times factor."""
    n,p,q = map(index,(n,p,q))
    if min(n,p,q)<0 or len(factor)>2 or any(a not in 'GKgk' for a in factor):
        raise ValueError("Use nonnegative powers and at most two letters from G,K,g,k.")
    weight = 2*n+p+q+sum(3 if a in 'Gg' else 4 for a in factor)
    if weight > sv.WMAX:
        raise ValueError('Product weight exceeds SV_WMAX.')
    terms = {('',()):Fraction(1)}
    for name in factor+'F'*n+'X'*p+'Y'*q:
        out = Counter()
        for (a,m),v in terms.items():
            for b,label,w in _atom(name):
                key = tuple(sorted(m+label))
                value = v*w
                for word,c in mzv.shuffle(a,b).items():
                    out[word,key] += value*c
        terms = {k:v for k,v in out.items() if v}
    return tuple((word,m,v) for (word,m),v in terms.items())


@lru_cache(None)
def _tensor(chart,word):
    """Combine chart substitution, Brown tensor and log-free shuffles once."""
    if isinstance(word,tuple):
        result = Counter()
        for item,prefix,value in word_product(*word):
            for left,right,label,c in _tensor(chart,item):
                result[left,right,tuple(sorted(prefix+label))] += c*value
        return tuple((left,right,label,c) for (left,right,label),c in result.items() if c)
    source = ({word:{():Fraction(1)}} if chart == 0 else
              sv.trans_1mz(word) if chart == 1 else sv.trans_inv(word))
    weights = Counter()
    for other,factor in source.items():
        for (anti,holo),coeff in sv.tensor(other).items():
            for label,c in mzv.mul(factor,coeff).items():
                for left,x in _logfree(holo):
                    for right,y in _logfree(anti):
                        weights[left,right,label] += c*x*y
    return tuple((left,right,label,c) for (left,right,label),c in weights.items() if c)


@lru_cache(None)
def _univariate(word, degree):
    """Log-free series through a whole block of degrees, to share prefixes."""
    series = expand._L_series(word,degree)
    return tuple(series.get((0,i),0) for i in range(degree+1))


@lru_cache(maxsize=131072)
def _binomial(j,m):
    """Coefficient of z^m in (1-z)^j."""
    if j < 0:
        return comb(m-j-1,m)
    return (-1)**m*comb(j,m)


@lru_cache(maxsize=262144)
def _factor(j,word,m):
    """Coefficient of z^m log^0(z) in (1-z)^j L_word(z)."""
    if not word:
        return _binomial(j,m)
    if m < word.count('1'):
        return 0
    row = _univariate(word,max(4,1<<(m-1).bit_length()))
    if not j:
        return row[m]
    bound = min(j,m) if j > 0 else m
    return sum(_binomial(j,u)*row[m-u] for u in range(bound+1) if row[m-u])


@lru_cache(maxsize=65536)
def _angular(i,k,r):
    """Triples (extra z power, extra b power, twice the angular weight)."""
    d = r-1-i-k
    if d < 0:
        return ()
    if not r:
        return ((-i,-1-k,2),) if i <= 0 and k <= -1 else ()
    if r < 0:
        # A polynomial (z-b)^(-r). Retain exponents 0,-1 after expansion.
        return tuple((-i-t,d+i+t,2*(-1)**(-r-t)*comb(-r,t))
                     for t in range(max(0,-d-i),min(-r,-i)+1))
    return (tuple((u,d-u,(-1)**r*comb(r-1-i-u,r-1))
                  for u in range(min(-i,d)+1)) +
            tuple((u,d-u,comb(i+u-1,r-1)) for u in range(max(0,r-i),d+1)))


@lru_cache(maxsize=131072)
def _moment(j,l,chart,word,u,v):
    result = Counter()
    for left,right,label,weight in _tensor(chart,word):
        x = _factor(j,left,u)
        if x:
            y = _factor(l,right,v)
            if y:
                result[label] += x*y*weight
    return tuple((label,c) for label,c in result.items() if c)


def _circle(i,j,k,l,r,chart,word,parity):
    # Both analytic factors here use 1-z, 1-b. Include their signs externally.
    result = Counter()
    for u,v,weight in _angular(i,k,r):
        for label,value in _moment(j,l,chart,word,u,v):
            result[label] += weight*value
    sign = -1 if parity&1 else 1
    return {label:sign*c/2 for label,c in result.items() if c}


def parts(i,j,k,l,r,word):
    """Counterclockwise contributions at zero, one and infinity, respectively."""
    i,j,k,l,r = map(index,(i,j,k,l,r))
    if not isinstance(word,str) or any(t not in '01' for t in word):
        raise ValueError('Expected a word in the letters 0 and 1.')
    if len(word) > sv.WMAX:
        raise ValueError('Word exceeds SV_WMAX.')
    return _parts(i,j,k,l,r,word)


def _parts(i,j,k,l,r,word):
    return (_circle(i,j,k,l,r,0,word,j+l),
            _circle(j,i,l,k,r,1,word,1+j+l+r),
            _circle(r-i-j,j,r-k-l-2,l,r,2,word,r))


@lru_cache(maxsize=131072)
def _boundary(i,j,k,l,r,word):
    c0,c1,cinf = (_parts if isinstance(word,tuple) else parts)(i,j,k,l,r,word)
    return tuple(mzv.add(mzv.add(cinf,c0,-1),c1,-1).items())


def boundary(i,j,k,l,r,word):
    """Finite part c_infinity - c_zero - c_one, with tuple keys such as ()."""
    if not isinstance(word,str):
        raise ValueError("Expected a binary string.")
    return dict(_boundary(i,j,k,l,r,word))


def coefficients(i,j,k,l,r,n,p,q,factor=''):
    """Boundary of F^n X^p Y^q times up to two G, K, g or k factors. Return string keys."""
    i,j,k,l,r,n,p,q = map(index,(i,j,k,l,r,n,p,q))
    spec = n,p,q,factor
    word_product(*spec)
    return {'*'.join(label) or '1':v for label,v in _boundary(i,j,k,l,r,spec)}

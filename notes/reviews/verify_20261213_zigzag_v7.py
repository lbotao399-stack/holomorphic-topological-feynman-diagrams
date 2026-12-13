"""Endpoint word bounds and checks for the path with two triangles.

The default regenerates the complete plane integrand from the original
scalar archive. --plane accepts a compressed JSON copy of those rows,
checked against the digest in case_67.json.
"""
import argparse
from collections import Counter
from fractions import Fraction as Q
import gzip
import json
from pathlib import Path

from verify_20261213_zigzag import ZIG, digest, invert, nz, require, sv
from boundary_words import coefficients
from integrate_z5 import integrate
from multiply import from_record
from ordinary_words import labels
import mzv


def endpoint_table():
    """Check all chart substitutions and tensors, including every lower word."""
    require(sv.WMAX >= 9, 'SV_WMAX must be at least nine')
    seen = set()
    by_degree = {}
    for degree in range(10):
        for w in sv.words(degree):
            for chart in ({w:{():1}}, sv.trans_1mz(w), sv.trans_inv(w)):
                for u,c in chart.items():
                    for (s,t),d in sv.tensor(u).items():
                        for monomial in mzv.mul(c,d):
                            require(len(s)+len(t)+sum(mzv.IWEIGHT[k] for k in monomial)==degree,
                                    ('inhomogeneous coefficient',w,u,s,t,monomial))
                            require(set(monomial) <= {'z3','z5','z7','z9'},('extra period',w,monomial))
                            seen.add('*'.join(monomial) or '1')
        if degree in (7,9):
            by_degree[degree] = dict(words=2**(degree+1)-1, labels=sorted(seen))
    return by_degree


def tangent_table():
    """Eliminate all exceptional terms using the real derivative directly."""
    zero = lambda n,p,q,h='': labels(-1,0,-1,0,n,p,q,h)
    one = lambda n,p,q,h='': labels(0,-1,0,-1,n,p,q,h)
    cases = []
    for n,p,h in ((3,0,''),(3,1,''),(3,2,''),(2,0,'K')):
        require(not coefficients(0,0,0,0,1,n,p+1,0,h), 'logarithmic boundary')
        require(not zero(n,p,0,h), 'odd integrand')
        out = Counter()
        def add(row,c):
            for m,v in row.items():
                out[m] += c*v
        if n == 3:
            add(zero(2,p+1,1), Q(-3,2*p+2))
            add(one(2,p+2,0), Q(3,2*p+2))
            if p == 2:
                cubic = nz(out)
        else:
            add(zero(1,1,1,'K'), -1)
            add(one(1,2,0,'K'), 1)
            add(zero(2,1,0,'G'), Q(3,4))
            add(zero(2,3,1), Q(-1,8))
            add(cubic, Q(1,4))
        expected = {m:str(v) for m,v in sorted(nz(out).items())}
        value = integrate([(0,0,-1,0,1,n,p,0,h,'1')],tangent=True)
        require(expected == value, ('logarithmic tangent',n,p,h,expected,value))
        cases.append(dict(F=n, X=p, factor=h, channels=value))
    return cases


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--archives',type=Path,default=Path('/tmp'))
    parser.add_argument('--plane',type=Path)
    args = parser.parse_args()
    chart = endpoint_table()
    tangent = tangent_table()
    if args.plane:
        rows = json.loads(gzip.decompress(args.plane.read_bytes()))
    else:
        archive = json.loads(gzip.decompress((args.archives/'case_067_polynomial.json.gz').read_bytes()))
        original = json.loads((ZIG/'original_v7.json').read_text())['67']
        require(digest(archive)==original['record_sha256'], 'source archive')
        rows = list(from_record(archive))
        del archive
    moved = invert(rows)
    require(sorted(invert(moved))==sorted((*r[:-1],Q(r[-1])) for r in rows), 'involution')
    receipt = {}
    value = integrate(moved,receipt=receipt,tangent=True)
    expected = json.loads((ZIG/'case_67.json').read_text())
    require(expected['index']==67 and digest(sorted(rows))==expected['plane_sha256'], 'plane digest')
    require(receipt['diagonal_terms']==0 and value==expected['channels'], 'channels')
    require(receipt['boundary']!=expected['boundary'], 'unchanged boundary')
    print(json.dumps(dict(endpoints=chart, tangents=tangent, index=67,
                          plane_sha256=expected['plane_sha256'], direct_rows=len(rows),
                          inverted_rows=len(moved), boundary=receipt['boundary'],
                          ordinary=len(receipt['simple_poles']), channels=value),indent=2))


if __name__=='__main__':
    main()

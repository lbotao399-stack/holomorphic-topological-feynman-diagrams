"""Check the five complete Z5 integrands by rational recurrences and both chart changes.

Run after original_z5.py --output /tmp. Only the direct scalar archives,
the spectral contraction and the final published coefficients are inputs.
"""
import argparse
from collections import Counter, defaultdict
from fractions import Fraction as Q
from functools import lru_cache
import gzip
from hashlib import sha256
import json
from math import comb
import os
from pathlib import Path
import sys

from flint import fmpq_mat

ROOT = Path(__file__).resolve().parents[2]/'explore/circuit-general'
ZIG = ROOT/'zigzag-angular'
sys.path.insert(0, str(ZIG))
os.environ.setdefault('SV_WMAX', '9')
import integrate_z5
from boundary_words import word_product
from multiply import from_record
from plane import divisions
import sv

IDS = (49, 51, 53, 54, 58)
LABELS = ('1', 'z3', 'z5', 'z3*z3', 'z7')


def require(condition, reason):
    if not condition:
        raise ArithmeticError(str(reason))


def digest(data):
    return sha256(json.dumps(data, sort_keys=True, separators=(',', ':')).encode()).hexdigest()


def nz(terms):
    return {k:c for k,c in terms.items() if c}


def words_test():
    """Check every lower() derivative by stripping the final letter of each word."""
    by_atom = {}
    for atom in ('F', 'G', 'K'):
        terms = word_product(1,0,0) if atom == 'F' else word_product(0,0,0,atom)
        change = {}
        for w,m,c in terms:
            require(not m, 'unexpected zeta in atom')
            change = sv.s_add(change, sv.trans_inv(w), c)
        by_atom[atom] = change
    require(by_atom == {'F': {'01': {():-1}, '10': {():1}},
                        'G': {'010': {():1}, '000': {():-1}},
                        'K': {'0100': {():-1}, '0010': {():1}}}, 'inversion of atoms')
    # Enumerate all numerator products through weight eight.
    products = set()
    for left in ('','G','K','g','k'):
        for right in ('','G','K','g','k'):
            f = ''.join(sorted(left+right))
            d = sum(3 if t in 'Gg' else 4 for t in f)
            for n in range((8-d)//2+1):
                for p in range(9-d-2*n):
                    for q in range(9-d-2*n-p):
                        products.add((n,p,q,f))
    for n,p,q,f in sorted(products):
        a,b = Counter(),Counter()
        for w,m,c in word_product(n,p,q,f):
            if w:
                a[w[-1],w[:-1],m] += c
        for i,j,r,x,y,g,v in integrate_z5.lower(n,p,q,f):
            pole = {(-1,0):'0', (0,-1):'1'}[i,j]
            for w,m,c in word_product(r,x,y,g):
                b[pole,w,m] += c*v
        require(nz(a) == nz(b), ('derivative',n,p,q,f))
    return len(products)


@lru_cache(None)
def split(i,j):
    """Use z=(z-1)+1, z-1=z-1 or 1=z-(z-1) until a single power remains."""
    if not j or (not i and j<0):
        return {(i,j):1}
    if j>0:
        parts = ((i+1,j-1,1), (i,j-1,-1))
    elif i>0:
        parts = ((i-1,j+1,1), (i-1,j,1))
    else:
        parts = ((i+1,j,1), (i,j+1,-1))
    out = Counter()
    for x,y,c in parts:
        for key,v in split(x,y).items():
            out[key] += v*c
    return nz(out)


@lru_cache(None)
def principal(a,r):
    """Divide x^a by (x-y)^r by x=y+(x-y) or 1=(x-(x-y))/y."""
    if not a or not r:
        return {(a,0,r):1}
    if a>0:
        parts = ((a-1,r,1,1), (a-1,r-1,0,1))
    else:
        parts = ((a+1,r,-1,1), (a,r-1,-1,-1))
    out = Counter()
    for power,order,delta,sign in parts:
        for (x,y,t),c in principal(power,order).items():
            out[x,y+delta,t] += c*sign
    return nz(out)


checked = set()


def verified_division(i,j,k,l,r):
    """Rebuild each distinct partial fraction table without a Taylor formula."""
    spec = (i,j,k,l,r)
    table = divisions(*spec)
    if spec not in checked:
        require(r>=0, 'polynomial diagonal')
        out = Counter()
        for (a,b),c in split(i,j).items():
            for (x,y,t),d in principal(a+b,r).items():
                for (u,v),e in split(k+(0 if b else y), l+(y if b else 0)).items():
                    out[0 if b else x, x if b else 0, u,v,t] += c*d*e
        require(nz(out) == dict(table) and len(nz(out)) == len(table), ('division',spec))
        checked.add(spec)
    return table


def invert(rows):
    terms = defaultdict(Q)
    for i,j,k,l,r,n,p,q,h,c in rows:
        require(h in ('','G','K'), 'more than one ladder')
        for t in range(q+1):
            key = (r-i-j-2,j,r-k-l-2,l,r,n,p+t,q-t,h)
            a = Q(c)*(-1)**((j+l+r+n+p+t+(h=='K'))%2)*comb(q,t)
            terms[key] += a
            if h=='G':
                terms[key[:6]+(p+t+3,q-t,'')] -= a/6
    return [(*k,v) for k,v in terms.items() if v]


def reflect(rows):
    return [(j,i,l,k,r,n,q,p,h.swapcase(),Q(c)*(-1)**((i+j+k+l+r+n)%2))
            for i,j,k,l,r,n,p,q,h,c in rows]


def replay(index, directory):
    folder = ROOT/'missing-core-scalar-20261209' if index == 49 else directory
    with gzip.open(folder/f'case_{index:03}_polynomial.json.gz', 'rt') as stream:
        data = json.load(stream)
    require(data['index']==index and data['q']==7, 'archive metadata')
    original = json.loads((ZIG/'original_z5.json').read_text())[str(index)]
    require(digest(data)==original['record_sha256'], 'input digest')
    rows = list(from_record(data))
    direct = sorted((*row[:-1], Q(row[-1])) for row in rows)
    result = dict(index=index, scalar_terms=len(data['terms']), direct_rows=len(rows),
                  plane_sha256=digest(sorted(rows)))
    del data
    for transform in (invert,reflect):
        moved = transform(rows)
        require(sorted(transform(moved))==direct, (index,'involution',transform.__name__))
        receipt = {}
        value = integrate_z5.integrate(moved, receipt=receipt)
        require(receipt['diagonal_terms']==0, 'residual diagonal')
        require(set(value)==set(LABELS), (index,'channels'))
        if 'channels' in result:
            require(result['channels']==value, (index,'mismatched chart values'))
        result['channels'] = value
        result[transform.__name__] = dict(terms=len(moved), boundary=receipt['boundary'],
                                          ordinary=len(receipt['simple_poles']))
    print('Checked',index,file=sys.stderr,flush=True)
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--archives',type=Path,default=Path('/tmp'))
    args = parser.parse_args()
    products = words_test()
    integrate_z5.divisions = verified_division
    results = [replay(i,args.archives) for i in IDS]
    reported = json.loads((ZIG/'z5.json').read_text())['cases']
    require(tuple(item['index'] for item in reported)==IDS, 'reported order')
    for item,source in zip(results,reported):
        for field in ('scalar_terms','plane_sha256','channels'):
            require(item[field]==source[field],(item['index'],field))
        for transform in ('invert','reflect'):
            require(item[transform]['boundary']!=source['boundary'], 'unchanged boundary')
    matrix = fmpq_mat([[r['channels'][label] for label in LABELS] for r in results])
    require(matrix.det()!=0, 'singular historical table')
    print(json.dumps(dict(cases=results, ordered_channels=LABELS, determinant=str(matrix.det()),
                          derivatives=products, rational_divisions=len(checked)),indent=2))


if __name__=='__main__':
    main()

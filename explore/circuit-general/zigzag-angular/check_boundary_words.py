"""Replay all binary word boundaries through weight six or eight."""
from fractions import Fraction
from functools import cache
from itertools import product
import json
from pathlib import Path
from random import Random
import sys

from boundary_words import boundary, coefficients, parts
import expand
import mzv
import rat
import sv
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'three-stars'))
from boundary import boundary as triangle_boundary
from test_boundary import angular


def direct(i,j,k,l,r,word):
    """Use full graphical log-Laurent series and direct residues at 0, +1, -1."""
    h = sv.SVF.rat(rat.x_power(i)*rat.xm1_power(j)*
                   (rat.x_power(k)*rat.xm1_power(l)).swap(),word)
    result = []
    for chart,f in enumerate((h,expand.svf_1mz(h),expand.svf_inv(h))):
        sign = (-1)**((0,r+1,r)[chart]&1)
        d = (r-1,r-1,1-r)[chart]
        value = {}
        for (logs,a,b),coeff in expand.expand0(f,d).items():
            if logs == 0 and a+b == d:
                weight = angular(a+r if chart == 2 else a,r)
                value = mzv.add(value,coeff,sign*weight)
        result.append(value)
    return tuple(result)


@cache
def product_words(n,p,q,name):
    def poly(w):
        return sv.SVF.rat(rat.ONE,w)
    x, y, s2, s3, s4 = (poly('0'),poly('1'),poly('10').scale(-1),
                       poly('100').scale(-1),poly('1000').scale(-1))
    f = s2.scale(2) + x*y
    g = s3.scale(2) - x*s2
    k = s4.scale(6) - (x*s3).scale(3) + (x*x*s2).scale(Fraction(1,2))
    h = poly('')
    for token in name:
        a = g if token.upper() == 'G' else k
        h = h*(a if token.isupper() else expand.svf_1mz(a))
    for factor in [f]*n+[x]*p+[y]*q:
        h = h*factor
    return tuple((w,m,next(iter(r.num.values()))) for w,m,r in h.terms())


def test(extended=False):
    cutoff = 8 if extended else 6
    words = sv.all_words(cutoff)
    charts = nonzero = 0
    for w in words:
        for row in ((-1,-1,-1,-1,0),(1,0,0,0,0),(0,0,0,0,2),
                    (0,-1,0,0,1),(0,0,2,1,2)):
            obtained = parts(*row,w)
            expected = direct(*row,w)
            assert obtained == expected,(row,w,obtained,expected)
            assert boundary(*row,w) == mzv.add(mzv.add(expected[2],expected[0],-1),expected[1],-1)
            charts += 3
            nonzero += sum(map(bool,obtained))
    rng = Random(4127)
    combinations = fxy = identities = 0
    for n,p,q in product(range(4),repeat=3):
        if n+p+q <= 3:
            for _ in range(45):
                row = tuple(rng.randint(-7,8) for j in range(4))+(rng.randint(0,13),)
                value = triangle_boundary(*row,n,p,q)
                assert coefficients(*row,n,p,q) == ({'1':value} if value else {})
                fxy += 1
    names = ['','G','K']
    if extended:
        names += ['g','k']+[a+b for a,b in product('GKgk',repeat=2)]
    for name in names:
        degree = sum(3 if x.upper()=='G' else 4 for x in name)
        for n,p,q in product(range(1+cutoff//2),range(cutoff+1),range(cutoff+1)):
            if degree+2*n+p+q>cutoff:
                continue
            terms = product_words(n,p,q,name)
            for row in ((1,0,-1,0,2),(-2,1,1,-2,3),(1,0,2,1,0),(0,2,4,-1,4)):
                total = {}
                for word,label,value in terms:
                    total = mzv.add(total,mzv.mul(boundary(*row,word),{label:value}))
                out = {'*'.join(k) or '1':v for k,v in total.items()}
                assert coefficients(*row,n,p,q,name) == out,(row,n,p,q,name)
                combinations += 1
    for w in words:
        for r in range(-2,6):
            i,j,k,l = (rng.randint(-4,4) for _ in range(4))
            a = boundary(i+1,j,k,l,r,w)
            assert mzv.add(a,boundary(i,j+1,k,l,r,w),-1)==boundary(i,j,k,l,r,w)
            assert mzv.add(a,boundary(i,j,k+1,l,r,w),-1)==boundary(i,j,k,l,r-1,w)
            identities += 2
    # Check that mutation by a caller cannot affect subsequent results.
    term = boundary(0,0,0,0,1,'')
    term.clear()
    assert boundary(0,0,0,0,1,'') == {():Fraction(1,2)}
    return dict(binary_words=len(words),individual_circles=charts,nonzero_circles=nonzero,
                triangle_comparisons=fxy,product_checks=combinations,
                rational_identities=identities)


if __name__ == '__main__':
    print(json.dumps(test('--extended' in sys.argv),indent=2))

"""Integer and rational checks for residual scaling and the vector calculation."""

from fractions import Fraction
from itertools import permutations, product
from math import comb
import json


def pairs():
    # Bottom values: twice mass, rotation plus five times ghost number.
    fields = dict(mu=(-1, 7), gamma=(-2, 8), beta=(-3, 15), nu=(0, 0))
    observed = {}
    for a, b in [('mu', 'gamma'), ('nu', 'beta')]:
        for r in range(6):
            for t in range(2):
                x = (fields[a][0] + r + t, fields[a][1] - 3*r - 5*t)
                y = (fields[b][0] + 6-r-t, fields[b][1] - 3*(5-r) - 5*(1-t))
                assert (x[0]+y[0], x[1]+y[1]) == (3, -5)
                observed[f'{a}{r}{t}'] = x
                observed[f'{b}{5-r}{1-t}'] = y
    for key in ['mu10', 'mu01', 'gamma20', 'gamma11', 'beta30', 'beta21']:
        assert observed[key][0] == 0
    return observed


def pieces():
    rows = []
    for l, r, t in product(range(6), range(6), range(2)):
        if (l-r) % 5:
            continue
        # Eliminate h from the two charge equations.
        d, mod = divmod(8+r+2*t, 3)
        if mod:
            continue
        d += l
        profiles = []
        for w in range(d+1):
            for b in range(min(w, d-w)+1):
                nx, ng = d-w-b, w-b
                # Total parity including translation generators.
                if (nx+b+l+r+t) % 2:
                    continue
                h, rem = divmod(16+d+w-l-r-t, 2)
                if rem or h < 0:
                    continue
                k, rem = divmod(h+ng-nx, 5)
                if rem:
                    continue
                assert 7*nx+8*ng+15*b-2*h-7*l-3*r-5*t == 0
                assert 2*h-nx-2*ng-3*b+l+r+t == 16
                reason = 'full wedge'
                if (l,r,t) != (5,5,1):
                    if not w:
                        if d < 5:
                            assert k > 0
                            reason = 'fewer than five vector momenta'
                        else:
                            assert (d,k) == (8,0)
                            reason = 'vector transgression'
                    elif nx < 5:
                        reason = 'fewer than five translations'
                    else:
                        remaining_momenta = nx-5 + w-1
                        assert remaining_momenta <= 4
                        assert (5-remaining_momenta)*(k+1) > ng
                        reason = 'annihilated directions'
                profiles.append([w,b,k,h,reason])
        rows.append(dict(exterior=[l,r,t], degree=d, profiles=profiles))
    assert {tuple(r['exterior']) for r in rows} == {
        (1,1,0), (4,4,0), (2,2,1), (0,5,1), (5,5,1)
    }
    return rows


def sign(p):
    return (-1)**sum(a > b for i,a in enumerate(p) for b in p[i+1:])


def matrix_witness():
    # Alternating trace of five matrices from their nonzero entries.
    matrices = [
        [(0,1,1)], [(1,0,1)], [(0,2,1)], [(2,0,1)],
        [(0,0,2), (1,1,-1), (2,2,-1)]
    ]
    total = 0
    for p in permutations(range(5)):
        for w in product(*(matrices[j] for j in p)):
            if all(w[j][1] == w[(j+1)%5][0] for j in range(5)):
                z = sign(p)
                for _, _, a in w:
                    z *= a
                total += z
    assert total == 30
    # On e_1,e_2 and the two indicated quadratic fields, pair translation
    # n with that field whose lower indices are both n. Use the coefficient
    # of the product of four odd polarization parameters.
    terms = [(0, 2, 1, 0), (1, 3, 0, 1)]
    square = sum(sign((i,j,k,l)) for i,j,a,b in terms for k,l,c,d in terms
                 if b == c and a == d)
    assert square == -2
    return dict(alternating_fifth=total, quadratic_trace=square)


def transgressions():
    # In the universal graded trace, dtheta=A-theta^2 and dA=A theta-theta A.
    # Use t for theta, a for curvature and resolve graded cyclicity exactly.
    def add(out, w, z):
        rotations = []
        for i in range(len(w)):
            h = (-1)**(w[:i].count('t') * w[i:].count('t'))
            rotations.append((w[i:]+w[:i], h))
        least = min(a for a,_ in rotations)
        signs = {h for a,h in rotations if a == least}
        if len(signs) == 1:
            out[least] = out.get(least, 0) + z * signs.pop()

    result = {}
    for n in (2,3,4):
        primitive = {}
        for factors in product(('a','tt'), repeat=n-1):
            k = factors.count('tt')
            z = sum(Fraction(n * comb(k,j) * (-1)**(k-j), n+j) for j in range(k+1))
            add(primitive, 't'+''.join(factors), z)
        boundary = {}
        for w,z in primitive.items():
            for i,letter in enumerate(w):
                fragments = ['a','tt'] if letter == 't' else ['at','ta']
                for j,u in enumerate(fragments):
                    add(boundary, w[:i]+u+w[i+1:], z*(-1)**(w[:i].count('t')+j))
        assert {w:z for w,z in boundary.items() if z} == {'a'*n:1}
        assert primitive['t'*(2*n-1)]
        result[n] = {w:str(z) for w,z in sorted(primitive.items()) if z}
    return result


if __name__ == '__main__':
    print(json.dumps(dict(
        doubled_mass_and_charge=pairs(),
        component_profile_columns=['w','b','k','h','test'],
        absolute=pieces(),
        witnesses=matrix_witness(),
        cyclic_transgressions=transgressions(),
    ), indent=2))

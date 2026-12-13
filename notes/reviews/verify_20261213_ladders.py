"""Check the three nested ladder densities, beta moments and detector sums."""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations
import json
from math import factorial, prod
from pathlib import Path
import sys

from flint import fmpq, fmpq_mat, fmpz_mat
import sympy as sp
from verify_20261213_bare_orbits import SIX, P, check, representatives

sys.path.insert(0, str(SIX/'ladders'))
from calculate import chart, vcore


def as_fraction(n):
    return F(int(n.numerator), int(n.denominator))


def cross(u,v):
    return u[0]*v[1]-u[1]*v[0]


def haf(B, cols):
    if len(cols) == 2:
        return B[cols[0], cols[1]]
    return sum(B[cols[0], cols[i]] * haf(B, cols[1:i] + cols[i+1:])
               for i in range(1,len(cols)))


def density(edges,t,charges):
    net = vcore.Net(14,edges)
    C = net.cycle_basis()
    y = net.currents(t,[(0,0)]*10+list(charges[:3]))
    T = fmpq_mat(19,19)
    for i,value in enumerate(t):
        T[i,i] = fmpq(value.numerator,value.denominator)
    V = fmpq_mat(C)
    M = V*T*V.transpose()
    B = V.transpose()*M.inv()*V
    U = as_fraction(M.det())
    psi = [[C[i][e]*fmpq(y[e][k].numerator,y[e][k].denominator) for e in range(19)]
           for k in range(2) for i in range(6)]
    # In the slice omitting the first edge, pick the six differentials
    # provided by the topological Pfaffian and expand the full 12 by 12
    # complementary holomorphic determinant.
    total = fmpq(0)
    bases = surviving = 0
    for J in combinations(range(1,19),6):
        minor = int(fmpz_mat([[row[e] for e in J] for row in C]).det())
        if not minor:
            continue
        bases += 1
        other = [j for j in range(1,19) if j not in J]
        determinant = fmpq_mat([[row[e] for e in other] for row in psi]).det()
        if determinant:
            surviving += 1
            total += (-1)**(sum(J)-21)*minor*determinant*haf(B,J)
    return -as_fraction(total)/(8*t[0]*U**2),U,bases,surviving


def geometry(chains):
    p = ((2,1),(1,-1),(-1,3),(-2,-3))
    at = list(map(F, ('1/3','1/5','2/7','1/7','1/4','1/3','2/5','3/7','3/4','1/4',
                      '3/10','1/5','1/6','1/2','3/8','1/3','4/5','2/7')))
    edges,times,shapes = chart(chains,at)
    check(min(times)>0,'positive point')
    value,U,bases,surviving = density(edges,times,p)
    z = sp.symbols('z:18')
    t = sp.Matrix(chart(chains,z)[1])
    jac = t.row_join(t.jacobian(z))
    volume = abs(F(jac.subs(dict(zip(z,at))).det(method='domain-ge')))
    a,b = at[:2]
    amp = F(15,8)*(1-a-b)
    rad = a*b*(1-a-b)
    for i,shape in enumerate(shapes):
        x,s,y,h,v,u,m,n = at[2+8*i:10+8*i]
        inner = u*u if shape==(1,3) else -u*(1-u)
        amp *= x*y*v*inner*(m-n)**2*cross(*p[2*i:2*i+2])**3
        rad *= x*v/(u*(1-u))
    check((volume*value)**2 == U*amp**2*rad and value*amp < 0,'density and sign')
    return {'nonzero_cycle_minor_count': bases, 'nonzero_complementary_minors':surviving,
            'density_times_sqrt_U':str(value), 'U':str(U), 'chart_volume':str(volume),
            'shapes':[list(c) for c in shapes]}


def verify():
    graphs = json.loads((SIX/'census/graphs_10.json').read_text())
    colors = json.loads((SIX/'census/six_loop_colors.json').read_text())
    old = json.loads((SIX/'ladders/values.json').read_text())
    result = []
    total = Counter()
    # Remove sqrt(pi) from each Gamma(j+1/2).
    def gamma(j):
        return F(factorial(2*j),4**j*factorial(j))
    radial = gamma(1)**2 * gamma(2) / gamma(5)
    common = (F(2,5)-F(2,7))*(F(1,2)-F(1,3))*F(2,5)
    tail = F(2,3)-F(1,2)
    arm = {(1,3): common * tail/2 * gamma(2)/2,
           (2,2): -common * tail * gamma(1)**2/2}
    for i in range(3):
        g = graphs[i]
        record = old['graphs'][i]
        receipt = geometry(g['chains'])
        check(receipt['shapes']==record['shapes'], 'subdivisions')
        factor = -F(15,8)*radial*prod(arm[tuple(s)] for s in record['shapes'])
        check(str(factor)==record['geometric_multiplier'], 'geometric multiplier')
        _,_, picked = representatives(g,colors[i]['bare'])
        weights = Counter()
        for p, size, coeffs in picked:
            m = cross(P[p[0]],P[p[1]])**3 * cross(P[p[2]],P[p[3]])**3
            for rank, value in coeffs:
                weights[rank] += size*m*value
        check({str(k):v for k,v in weights.items() if v} == record['alternating_rank_weights'], 'rank')
        value = {str(k):factor*w/g['aut'] for k,w in weights.items() if w}
        check({k:str(c) for k,c in value.items()}==record['normalized_detector'], 'detector')
        total.update(value)
        result.append(dict(graph=i,geometry=receipt,orbits=len(picked),
                           detector={k:str(c) for k,c in value.items()}))
    answer = {k:str(c) for k,c in total.items() if c}
    check(answer==old['detector_divided_by_epsilon_pi_nu_cubed'],'combined')
    return dict(graphs=result,combined=answer,radial=str(radial),arm=list(map(str,arm.values())))


if __name__ == '__main__':
    print(json.dumps(verify(),sort_keys=True,indent=2))

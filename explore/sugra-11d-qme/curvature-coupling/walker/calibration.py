"""Compare form and ordered-word signs, then eliminate the physical coefficients."""
from itertools import combinations, permutations
from math import factorial
import json

import sympy as sy


def sign(word):
    return (-1)**sum(a>b for i,a in enumerate(word) for b in word[i+1:])


def triple():
    # 0..4 are holomorphic. 5..9 are antiholomorphic, and 10 is real.
    labels = tuple(range(5,11))
    arrangements = 0
    checked = 0
    totals = [0,0]
    for a in combinations(labels,2):
        left = tuple(i for i in labels if i not in a)
        for b in combinations(left,2):
            c = tuple(i for i in left if i not in b)
            blocks = a,b,c
            arrangements += 1
            for alpha,p,beta,q,gamma in permutations(range(5)):
                potentials = alpha,beta,gamma
                momenta = (((p,-1),(q,-1)),((p,1),),((q,1),))
                waves = [(x,)+y for x,y in zip(potentials,blocks,strict=True)]
                expected = sign((alpha,p,beta,q,gamma))*sign(a+b+c)
                total = 0
                for i,j,k in permutations(range(3)):
                    value = 0
                    for v,m in momenta[j]:
                        for w,n in momenta[k]:
                            if v==w:
                                continue
                            forms = waves[i]+(v,)+waves[j]+(w,)+waves[k]
                            value += m*n*sign(forms)
                    assert value == expected
                    checked += 1
                    total += value
                assert total == factorial(3)*expected
                totals[int(total>0)] += 1
    return dict(arrangements=arrangements, signs=checked, negative_positive=totals)


def eliminate():
    phase, hbar, a, b, k2, pi = sy.symbols('phase hbar a beta kappa_squared pi', nonzero=True)
    # k2 = kappa_11^2, b = beta, and a rescales the physical potential.
    factor = phase*hbar/(2*k2)
    cubic = -factor*a**3
    fourth_chern = factor*a*b/24
    beta3 = k2**2/(256*pi**10)
    quotient = sy.cancel(fourth_chern**3/(cubic*hbar**2)).subs(b**3,beta3)
    ratio = sy.factor(quotient)
    assert ratio == -phase**2/(1024*pi**10*24**3)
    calibration = sy.cancel((63/(256*pi**10))/ratio)
    target = calibration.subs(phase,sy.I)
    assert target == 252*24**3 == 3483648
    assert calibration.subs(phase,1)==-target
    return dict(ratio=str(ratio), required_unit_coefficients={
        'oscillatory':int(target), 'real_exponential':int(calibration.subs(phase,1))})


if __name__=='__main__':
    print(json.dumps(dict(cubic=triple(), calibration=eliminate()), sort_keys=True, indent=1))

"""Two annular insertions. No imports from boundary or two-loop codes."""
from collections import Counter
from fractions import Fraction as Q
from itertools import permutations, product
import json
from math import factorial as fac

def bracket(a, b):
    return [(i*j*k, ab) for i, u in a for j, v in b
            for k, ab in ((1, u+v), (-1, v+u))]

def letter(a):
    return [(1, a)]

def reduced(v):
    return {a: b for a, b in sorted(v.items()) if b}

def trace(word):
    return min((word[i:]+word[:i] for i in range(len(word))), default='')

def after(word, slot):
    i = word.index(slot)
    return word[i+1:]+word[:i]

def ribbon(d, x, y):
    # Incoming colors inserted at their actual slots, F always fixed.
    U = bracket(letter('r'), letter(d))
    V = bracket(letter('r'), bracket(letter('s'), letter(x)))
    W = bracket(letter('s'), letter(y))
    for slots in permutations(range(3)):
        for i, j, k in product(U, V, W):
            a = [None]*3
            for pos, node in zip(slots, (i, j, k)):
                a[pos] = node[1]
            A, B = after(''.join(a)+'F', 'r').split('r')
            if 's' not in A:
                A, B = B, A
            if 's' not in B:
                genus = 0
                target = after(A, 's').split('s') + [B]
            else:
                genus = 1
                target = [after(A, 's')+after(B, 's')]
            if any(len(w) == 1 for w in target):
                continue
            strings = sorted(trace(w) or 'N' for w in target)
            yield str(genus)+' '+' '.join(strings), i[0]*j[0]*k[0]

def ad(k, X):
    for _ in range(k):
        X = bracket(letter('a'), X)
    return X

def sign(word):
    return (-1)**sum(a > b for i,a in enumerate(word) for b in word[i+1:])

def main():
    # Two independent colored waves at x,y. Exact simplex moments.
    moments = 0
    for a,b in product(range(17), repeat=2):
        # expand s^a=(t_2+t_3)^a, t^b=t_3^b with t_1+t_2+t_3=1
        area = sum(Q(fac(a)*fac(i+b),fac(i)*fac(a+b+2)) for i in range(a+1))
        assert area == Q(1,(b+1)*(a+b+2))
        moments += 1
    # The 2:1 weights arise from ordered positions s,t.
    weights = [Q(2,(b+1)*(a+b+2)) for a,b in [(1,0),(0,1)]]
    assert sum(weights) == 1
    eps = [('+','-',1),('-','+',-1)]
    # label k records p^X,p^Y,u^Z (symmetric on two last indices).
    spins = [''.join((a,b,*uv)) for a,b,uv in product('+-','+-',['++','+-','--'])]
    free = [Counter(),Counter()]
    surf = [Counter(),Counter()]
    rays = 0
    for d,x,y in permutations('XYZ'):
        if d == 'Z':
            continue
        edge = int(y == 'Z')
        # Fierz expansion for arbitrary N and free Lie expansion for
        # arbitrary metric Lie algebra, polarized on a,a,a.
        free_terms = bracket(ad(2,letter(d)), ad(1,letter(y)))
        planar_and_join = list(ribbon(d,x,y))
        for a,b,e in eps:
            for h,n,f in eps:
                jets = {d:a,x:h,y:n}
                key = jets['X']+jets['Y']+''.join(sorted((b,jets['Z'])))
                # First ghost spectator crosses the second odd operation.
                mult = -sign(d+x+y)*e*f
                for t,w in free_terms:
                    free[edge][key, trace(x+w)] += t*mult
                for w,t in planar_and_join:
                    surf[edge][key,w] += t*mult
                    rays += 1
    # Tangent tensor from varying either Hessian in an antisymmetric pair
    # with unrestricted bracket color. Scaled by -4g here.
    tensor = Counter()
    for a,b,e in eps:
        for h,n,f in eps:
            for l,r,s in ((a+h,b+n,1),(b+n,a+h,1)):
                for first in (l,l[::-1]):
                    tensor[first+''.join(sorted(r))] += Q(s*e*f,4)
    # Metric-Lie algebra result in units 6 i g^3/(3 (64 pi^2)^2)
    # after common polarization. Keep all cyclic word coefficients.
    form = Counter()
    for s,w in ad(3,bracket(letter('X'),letter('Y'))):
        form[trace('Z'+w)] += s
    result = {}
    free_count = 0
    for key in spins:
        expected = {w:-tensor[key]*v for w,v in reduced(form).items() if tensor[key]}
        actual = reduced(Counter({w: sum(3*wt*part[key,w]
                             for wt,part in zip(weights,free))
                             for k,w in set(free[0])|set(free[1]) if k == key}))
        assert actual == expected
        free_count += len(actual)
        # Reconstruct the 4-color bracket by direct word multiplication.
        expected = Counter()
        for s,w in bracket(bracket(letter('X'),letter('Y')),letter('Z')):
            expected['0 '+trace('F'+w)+' N N'] -= s*tensor[key]
            expected['1 '+trace('F'+w)] -= 6*s*tensor[key]
        near,far = [reduced({w:v for (k,w),v in part.items() if k==key}) for part in surf]
        assert not near and far == reduced(expected)
        result[key] = {'jet':str(tensor[key]), 'far':far}
    return {'simplex_moments':moments, 'weights':list(map(str,weights)),
            'metric_free_coefficients':free_count,'ribbon_terms_after_tracelessness':rays,
            'zero_near_ribbon':True,'channels':result}

if __name__ == '__main__':
    print(json.dumps(main(), indent=2, sort_keys=True))

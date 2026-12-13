"""Transport terminal Schwinger powers, with exact face and chart checks."""
from fractions import Fraction
from functools import cache
from itertools import combinations
import json
from math import factorial, prod

from routes import TARGETS, build, position, trees


def target_record(route,q,terms,denominator=1):
    """Integer Schwinger numerators in target order. No Gamma factors here."""
    name, dual, edges = TARGETS[route['core']]
    slots = route['target_slot']
    out = []
    for alpha,c in terms:
        # q-beta is the *target Schwinger* tuple for the period routines.
        assert len(alpha)==len(slots) and 0<min(alpha)<=max(alpha)<q
        powers = [0]*len(edges)
        for j,h in zip(slots,alpha,strict=True):
            powers[j] = q-h if dual else h
        assert sum(powers)==q*(len(edges)-len({v for e in edges for v in e})+1)
        assert int(c)==c
        out.append([powers,int(c)])
    assert denominator==int(denominator) and denominator>0
    return dict(target=name,core_edges=edges,q=q,terms=out,denominator=int(denominator))


@cache
def faces(edges):
    """Loop counts on all nonempty proper edge subsets."""
    out = []
    for k in range(1,len(edges)):
        for face in combinations(range(len(edges)),k):
            components = {v:v for e in edges for v in e}
            loops = 0
            for i in face:
                a,b = (components[v] for v in edges[i])
                if a==b:
                    loops += 1
                else:
                    components = {v:(a if c==b else c) for v,c in components.items()}
            out.append((face,loops))
    return tuple(out)


@cache
def example(edges,q):
    """Balanced floor/ceiling vector satisfying every strict inequality."""
    m = len(edges)
    rank = len({v for e in edges for v in e})-1
    base,left = divmod(q*(m-rank),m)
    for extras in combinations(range(m),left):
        alpha = tuple(base+int(i in extras) for i in range(m))
        if all(sum(alpha[i] for i in f)>q*h for f,h in faces(edges)):
            return alpha
    raise ArithmeticError('No balanced example')


def U(edges,t):
    return sum(prod(t[i] for i in range(len(edges)) if i not in tree) for tree in trees(edges))


def check(route,q):
    core, edges, slots = route['core'],route['edges'],route['target_slot']
    alpha = example(edges,q)
    target,expected,beta,factor = position(core,slots,alpha,q)
    rec = target_record(route,q,[(alpha,1)])
    assert rec['target']==target and rec['core_edges']==expected
    powers = tuple(rec['terms'][0][0])
    assert beta==tuple(q-x for x in powers)
    assert factor==Fraction(prod(factorial(q-x-1) for x in powers),factorial(q-1))
    assert all(sum(powers[i] for i in f)>q*h for f,h in faces(expected))
    # Compare the two log-chart integrands with the last terminal edge fixed.
    # Reciprocal inversion preserves the absolute log volume in this chart.
    t = [Fraction(2*j+1,j+1) for j in range(1,len(edges))]+[Fraction(1)]
    x = [None]*len(t)
    for j,b in zip(slots,t,strict=True):
        x[j] = 1/b if TARGETS[core][1] else b
    left = prod(a**d for a,d in zip(t,alpha,strict=True))/U(edges,t)**q
    right = prod(a**d for a,d in zip(x,powers,strict=True))/U(expected,x)**q
    assert left==right
    return dict(q=q,alpha=alpha,target_schwinger=powers,target_position=beta,
                gamma_factor=str(factor),face_tests=len(faces(edges))+len(faces(expected)))


def main():
    routes = build()['routes']
    seen = set()
    checks = []
    for index,route in routes.items():
        key = (route['core'],route['edges'],route['target_slot'])
        if key in seen:
            continue
        seen.add(key)
        checks.append(dict(index=index,core=route['core'],
                           examples=[check(route,q) for q in (8,9,16,17)]))
    print(json.dumps(dict(distinct_maps=len(seen),face_tests=sum(t['face_tests'] for r in checks
                          for t in r['examples']),checks=checks),indent=2))


if __name__=='__main__':
    main()

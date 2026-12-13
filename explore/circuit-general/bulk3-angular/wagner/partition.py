"""Choose a convergent pair and spectator for each term of an eleven-edge table."""
from collections import Counter
from itertools import product

from blocks import check, valid


def allocations(rec, proof):
    from calculate import layout, seeds

    left, right = (layout(rec['core_edges'], j) for j in (0, 1))
    H, c, x, y = left
    J, f, u, v = right
    edges = {tuple(sorted(e)) for e in rec['core_edges']}
    check(set(H) == {f,u,v} and set(J) == {c,x,y} and not set(H)&set(J), 'Partition')
    check(edges == {tuple(sorted(e)) for e in [*product(H,J),(x,y),(u,v)]}, 'Eleven edges')
    proof['charts'] = [list(left), list(right)]
    stats = Counter()
    minimum = 16
    for (a,w), (b,t) in zip(seeds(rec,left),seeds(rec,right),strict=True):
        check(w == t and valid(*a) and valid(*b), 'Completed pair conditions')
        def charge(z):
            return z[0][-1]+z[1][-1]
        total = charge(a)+charge(b)
        check(total == 16-a[2][-1]-b[2][-1] >= 2, 'Two-star sum')
        minimum = min(minimum,total)
        # Prefer a nonnegative spectator and a direct boundary when available.
        def priority(z):
            return (charge(z)<0, min(z[2])<=0, 0 not in z[0]+z[1],
                    min(z[0]+z[1])<0, z[-1])
        i = int(priority(a)>priority(b))
        z = (a,b)[i]
        check(charge(z)>=0, 'Negative sum')
        stats['chart_'+str(i)] += 1
        stats['forced_'+str(i)] += int(charge((b,a)[i])<0)
        stats['nonpositive_spectator'] += int(min(z[2])<=0)
        yield z, w
    proof['allocation'] = dict(stats,minimum=minimum)

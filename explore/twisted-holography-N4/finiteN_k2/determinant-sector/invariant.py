"""The complete det^n x det^n summand, for any width and external dimension.

On the dense invertible matrix chart set X=1.  The four residual invariants
are u=beta.alpha, z=b.c, v=b.alpha, w=beta.c.  v,w are exterior generators.
Keys are (m power, z power, u power, v/w mask).  No numerical fitting enters.
"""
from collections import defaultdict
from flint import fmpq
from polarized import column_matrix, rank


def reduce(p, q):
    out = defaultdict(fmpq)
    for (m, z, u, mask), a in p.items():
        assert min(m, z, u) >= 0
        if u > q or (mask in (1, 2) and u >= q) or (mask == 3 and u >= q):
            continue
        if mask == 3 and u == q - 1:
            out[(m, z + 1, q, 0)] -= a / fmpq(q)
        else:
            out[(m, z, u, mask)] += a
    return {k: a for k, a in out.items() if a}


def linear(terms, q):
    p = defaultdict(fmpq)
    for a, key in terms:
        if a:
            assert min(key[:3]) >= 0, (a, key)
            p[key] += a
    return reduce(p, q)


def delta(p, q):
    terms = []
    def put(a, m, z, u, mask):
        if a:
            terms.append((a, (m, z, u, mask)))
    for (m, z, u, mask), a in p.items():
        if mask == 0:
            for s, odd in ((1, 1), (-1, 2)):
                put(a * u * z * s, m, z-1, u-1, odd)
                put(-a * m * z * s, m-1, z-1, u, odd)
        elif mask in (1, 2):
            put(a * (q-u+z), m, z, u, 0)
            put(a * u * z, m, z-1, u-1, 3)
            put(a * m, m-1, z, u+1, 0)
            put(-a * m * z, m-1, z-1, u, 3)
        else:
            for s, odd in ((-1, 1), (1, 2)):
                put(a * (q-u+z) * s, m, z, u, odd)
                put(a * m * s, m-1, z, u+1, odd)
    return linear(terms, q)


def relative(p, q):
    terms = []
    for (m, z, u, mask), a in p.items():
        if mask == 0:
            if u:
                terms.extend([(a*u, (m,z,u-1,1)), (-a*u, (m,z,u-1,2))])
        elif mask in (1,2):
            terms.append((a,(m,z+1,u,0)))
            if u:
                terms.append((a*u,(m,z,u-1,3)))
        else:
            terms.extend([(-a,(m,z+1,u,1)), (a,(m,z+1,u,2))])
    return linear(terms,q)


def add(p, r, q, sign=1):
    return linear([(a,k) for k,a in p.items()]+[(sign*a,k) for k,a in r.items()],q)


def basis(q,N,width=2):
    out=defaultdict(list)
    def put(g,terms):
        if any(a and min(k[:3]) < 0 for a,k in terms):
            return
        p=linear(terms,q)
        if p:
            out[g].append(p)
    for a in range(q+1):
        put(0,[(1,(N-a,0,a,0))])
    for b in range(width):
        for a in range(q):
            for mask in (1,2):
                put(-2*b-1,[(1,(N-a+b,b,a,mask))])
    for b in range(1,width+1):
        for a in range(q):
            terms=[(1,(N-a+b,b,a,0))]
            if a: terms.append((a,(N-a+b,b-1,a-1,3)))
            put(-2*b,terms)
        if b<width:
            for a in range(1,q+1):
                put(-2*b,[(1,(N-a+b,b,a,0))])
    for g,bs in out.items():
        assert rank(bs)==len(bs),(q,N,g,'dependent basis')
    return dict(out)


def sector(q,N,width=2):
    bs=basis(q,N,width)
    source=basis(q,N+1,width)
    rel={g-1:[relative(p,q) for p in ps] for g,ps in source.items()}
    ims={g+1:[delta(p,q) for p in ps] for g,ps in bs.items()}
    for ps in bs.values():
        for p in ps: assert not delta(delta(p,q),q)
    for ps in source.values():
        for p in ps: assert not add(delta(relative(p,q),q),relative(delta(p,q),q),q)
    rel_rank={g:rank(ps) for g,ps in rel.items()}
    sum_rank={g:rank(rel.get(g,[])+ims.get(g,[])) for g in set(bs)|set(rel)|set(ims)}
    H={}
    for g,ps in bs.items():
        h=len(ps)-sum_rank.get(g,0)-sum_rank.get(g+1,0)+rel_rank.get(g+1,0)
        assert h>=0,(q,N,g,h)
        if h:H[g]=h
    return dict(external_dimension=q,N=N,width=width,letters=width*q,
                highest_dimensions={g:len(ps) for g,ps in bs.items()},
                relation_ranks=rel_rank,combined_ranks=sum_rank,cohomology=H)


if __name__=='__main__':
    import argparse,json
    a=argparse.ArgumentParser();a.add_argument('q',type=int);a.add_argument('N',type=int)
    a.add_argument('--width',type=int,default=2)
    args=a.parse_args()
    print(json.dumps(sector(args.q,args.N,args.width),sort_keys=True))

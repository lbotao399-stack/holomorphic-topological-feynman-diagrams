"""Matrix-entry checks of the corrected brane differential.

No imported word, fan or brane operators. The Q1 moments and every sign are
evaluated on ordered products. Python >= 3.10, standard library only.
"""
from argparse import ArgumentParser
from fractions import Fraction as F
from functools import cache
from itertools import permutations, product
from math import comb, factorial
from pathlib import Path
import json

N = 2
units = tuple(product(range(N), repeat=2))
# Kinds 0 to 4 in order are X, bar-psi, psi, bar-u, u.
def letter(mask, i, j, x=0, y=0):
    return 0, x, y, mask, i, j


def endpoint(kind, index, flavour=0):
    return kind, flavour, 0, 0, index, 0


def odd(v):
    return ((1 + v[3].bit_count()) & 1) if v[0] == 0 else int(v[0] <= 2)


def ghost(v):
    return not any(v[:4])


def put(out, word, value):
    if not value:
        return
    ord_odd = [v for v in word if odd(v)]
    if len(set(ord_odd)) != len(ord_odd):
        return
    parity = sum(x > y for i, x in enumerate(ord_odd) for y in ord_odd[i+1:])
    key = tuple(sorted(word))
    value = out.get(key, 0) + (-value if parity % 2 else value)
    if value:
        out[key] = value
    else:
        out.pop(key, None)


def add(*args):
    out = {}
    for f in args:
        for word, coeff in f.items():
            put(out, word, coeff)
    return out


def mul(f, g):
    out = {}
    for a, c in f.items():
        for b, d in g.items():
            put(out, a+b, c*d)
    return out


def mono(*vs):
    out = {}
    put(out, vs, 1)
    return out


def meson(masks, left=1, right=2, flavour=0, other=0):
    out = {}
    for indices in product(range(N),repeat=len(masks)+1):
        word = tuple(letter(m, i, j) for m, i, j in zip(masks, indices, indices[1:]))
        put(out, (endpoint(left, indices[0], flavour),) + word
            + (endpoint(right, indices[-1], other),), 1)
    return out


def delete(word, i):
    sign = -1 if odd(word[i]) and sum(map(odd,word[:i])) % 2 else 1
    return sign, word[:i]+word[i+1:]


def delta(f):
    out = {}
    for word, coeff in f.items():
        for i, v in enumerate(word):
            if v[0] not in (1, 2):
                continue
            dual = (5-v[0],) + v[1:]
            sign, rest = delete(word, i)
            if dual in rest:
                _, after = delete(rest, rest.index(dual))
                put(out, after, coeff*sign*rest.count(dual))
    return out


def bits(mask):
    return tuple(i for i in range(3) if (mask>>i)&1)


def epsilon(seq):
    return (-1)**sum(a>b for i,a in enumerate(seq) for b in seq[i+1:])


def classic(f, absolute=False):
    out = {}
    for word, coeff in f.items():
        for pos, v in enumerate(word):
            if v[0] != 0:
                continue
            _, x, y, mask, i, j = v
            pre = sum(map(odd,word[:pos]))
            for s in range(8):
                if s & ~mask:
                    continue
                t = s^mask
                sign = epsilon(bits(s)+bits(t))*(-1)**(
                    pre + mask.bit_count() + (s.bit_count()+1)*t.bit_count())
                for u, w, a in product(range(x+1),range(y+1),range(N)):
                    L, R = letter(s,i,a,u,w), letter(t,a,j,x-u,y-w)
                    if absolute or not (ghost(L) or ghost(R)):
                        put(out, word[:pos]+(L,R)+word[pos+1:], coeff*sign)
    return out


@cache
def colour(spokes):
    # commutate in matrix units, dual to E_ij is E_ji
    ans = []
    for a in units:
        vals = {a:1}
        for t,u in spokes:
            nxt = {}
            for (i,j), c in vals.items():
                if i == t:
                    nxt[u,j] = nxt.get((u,j),0) + c
                if j == u:
                    nxt[i,t] = nxt.get((i,t),0) - c
            vals = nxt
        for (i,j), c in vals.items():
            if c:
                ans.append((a,(j,i),c))
    return tuple(ans)


def triangle(x, y, r, s):
    # integral r^x s^y (1-r)^r0 (1-s)^s0 on the unit triangle
    return sum((-1)**(i+j)*comb(r,i)*comb(s,j)
               *F(factorial(x+i)*factorial(y+j),factorial(2+x+y+i+j))
               for i in range(r+1) for j in range(s+1))


@cache
def jets(inputs):
    # Assign each distinguishable input displacement to either output.
    n = len(inputs)-1
    coords = [(i,d) for i, jet in enumerate(inputs) for d in range(2)
              for _ in range(jet[d])]
    assert n == 1 or (n == 2 and not coords)
    out = {}
    for destinations in product((0,1),repeat=len(coords)):
        counts = [0]*4
        powers = [[0]*2 for _ in range(2)]
        for (i,d), end in zip(coords,destinations):
            counts[2*end+d] += 1
            powers[i][end] += 1
        if n == 1:
            weight = triangle(powers[1][0],powers[0][1],powers[0][0],powers[1][1])
        else:
            # int r1 r2 r4 on [0,1]^2 times the unit triangle
            weight = F(-2,24)
        for x,y in inputs:
            weight /= factorial(x)*factorial(y)
        for a in range(n+1):
            key = tuple(u+v for u,v in zip(counts,(a,n-a,n-a,a)))
            value = weight*comb(n,a)*(-1)**(n-a)
            for j in key:
                value *= factorial(j)
            out[key] = out.get(key,0)+value
    return tuple((key,c) for key,c in out.items() if c)


@cache
def odd_outputs(masks, pref):
    # Each theta-functional derivative is even. Replace its slot in situ
    # with its complementary thetas. pref counts prior odd spectators.
    rest, sign, used = [], 1, 0
    for mask, parity in zip(masks,pref):
        dual = 7^mask
        if dual & used:
            return ()
        used |= dual
        sign *= epsilon(bits(mask)+bits(dual))*(-1)**((parity+1)*dual.bit_count())
        rest.extend(bits(dual))
    ans = []
    for first in range(8):
        if first & used:
            continue
        second = first ^ used ^ 7
        theta = bits(first)+bits(second)+tuple(rest)
        crosses = (1+first.bit_count())*(3-first.bit_count()) + (1+second.bit_count())*len(rest)
        ans.append((first,second,sign*epsilon(theta)*(-1)**crosses))
    return tuple(ans)


def fan(f, n, consume_first=False):
    out = {}
    for word, coeff in f.items():
        positions = [i for i,v in enumerate(word) if not v[0]]
        for spots in permutations(positions,n+1):
            if consume_first and 0 not in spots:
                continue
            masks, prefix, others = [], [], []
            parity = 0
            for i,v in enumerate(word):
                if i in spots:
                    masks.append(v[3])
                    prefix.append(parity)
                else:
                    others.append(v)
                    parity ^= odd(v)
            signs = odd_outputs(tuple(masks),tuple(prefix))
            if not signs:
                continue
            colors = colour(tuple(word[i][4:] for i in spots))
            for (x,y,r,s), weight in jets(tuple(word[i][1:3] for i in spots)):
                for m1,m2,sign in signs:
                    for A,B,t in colors:
                        put(out, (letter(m1,*A,x,y),letter(m2,*B,r,s))+tuple(others), coeff*weight*sign*t)
    return out


def q(f,n):
    return fan(f,n) if n else classic(f)


def absolute(f,n):
    return fan(f,n) if n else classic(f,True)


def J(A,flavours):
    i,j = A
    out = {}
    for r in range(flavours):
        put(out,(endpoint(3,i,r),endpoint(2,j,r)),1)
        put(out,(endpoint(1,i,r),endpoint(4,j,r)),-1)
    return out


def curved(f,n,flavours):
    if not n:
        return {}
    out = {}
    for A in units:
        # The ghost is an extra leftmost slot. Keep precisely the terms eating it.
        g = {(letter(0,*A),)+w:v for w,v in f.items()}
        out = add(out,mul(J(A,flavours),fan(g,n,True)))
    return out


def brane(f,n,flavours=1):
    return add(q(f,n),curved(f,n,flavours)) if n else add(classic(f),delta(f))


def negative(f):
    return {w:-v for w,v in f.items()}


def witness(f):
    first = min(f)
    return dict(count=len(f), word=first, coefficient=str(f[first]))


def squares(f, flavours, depth):
    rows = []
    for n in range(depth+1):
        raw = add(*(q(q(f,i),n-i) for i in range(n+1)))
        correction = add(delta(curved(f,n,flavours)),curved(delta(f),n,flavours))
        assert not add(raw,correction)
        if n:
            assert raw
        summands = [brane(brane(f,i,flavours),n-i,flavours) for i in range(n+1)]
        assert not add(*summands)
        rows.append(dict(order=n, raw_square=witness(raw) if raw else None,
                         corrected_compositions=[len(g) for g in summands]))
    return rows


def empty_action(beta, f):
    degree = sum(map(odd,next(iter(beta)))) % 2
    part = mul(beta,delta(f))
    return add(delta(mul(beta,f)),part if degree else negative(part))


def relative_checks(f):
    # Test the full shifted action, including its scalar term on diagonal modes.
    g = brane(f,1,2)
    results = []
    for left,right in [(3,4),(1,4),(3,2)]:
        for a,b in units:
            beta = meson([],left,right,a,b)
            image = empty_action(beta,f)
            lhs = empty_action(beta,g)
            rhs = brane(image,1,2)
            assert lhs == (negative(rhs) if left == 3 and right == 4 else rhs)
            results.append([left,right,a,b,len(image),len(lhs)])
    return results


def stabilization(f,n):
    # N_character=1. Use GL(2) before specializing the character. Test the
    # equality with the empty generator retained on both sides.
    m = meson([],flavour=1,other=1)
    beta = meson([],3,4,1,1)
    left = brane(mul(m,f),n,2)
    right = mul(m,brane(f,n,1))
    discrepancy = add(left,negative(right))
    assert discrepancy
    preimage = {}
    for A in units:
        fresh = mono(endpoint(1,A[0],1),endpoint(2,A[1],1))
        g = {(letter(0,*A),)+w:v for w,v in f.items()}
        preimage = add(preimage,mul(fresh,fan(g,n,True)))
    raw = empty_action(beta,mul(m,preimage))
    dropped = mul(add(meson([],3,2,1,1),negative(meson([],1,4,1,1))),preimage)
    assert add(discrepancy,dropped) == raw
    return dict(order=n, discrepancy=witness(discrepancy), empty_action=len(raw),
                empty_products=len(dropped), preimage=len(preimage))


def integral(f):
    # Odd top normalization equals +2 on (bar-psi psi)^2.
    top = tuple(endpoint(i,j) for i in (1,2) for j in range(N))
    return {w[:-4]:-c for w,c in f.items() if w[-4:] == top and not any(v[0] for v in w[:-4])}


def berezin():
    assert integral(mul(meson([]),meson([]))) == {():2}
    f = mul(meson([7,7,1,2]),meson([]))
    rows = []
    for n in range(3):
        x = integral(brane(f,n))
        assert x and x == q(integral(f),n)
        rows.append(dict(order=n, image=witness(x)))
    return rows


def conjugation():
    generator = add(*(mul(mono(letter(0,*A)),J(A,1)) for A in units))
    exponential = term = {():1}
    for n in range(1,N*N+1):
        term = {w:c*F(1,n) for w,c in mul(generator,term).items()}
        exponential = add(exponential,term)
    assert not mul(generator,term)
    rows = []
    for i, f in enumerate([meson([7]),meson([7,1]),meson([7,7])]):
        transformed = mul(exponential,f)
        lhs = absolute(transformed,i)
        if not i:
            lhs = add(lhs,delta(transformed))
        rhs = mul(exponential,brane(f,i))
        assert lhs == rhs and rhs
        rows.append([i,len(transformed),len(rhs)])
    return rows


def relative_witness():
    f = meson([7,1])
    raw = add(q(q(f,0),1),q(q(f,1),0))
    word = mono(letter(1,0,0),letter(0,0,0,0,1),letter(0,0,1,1,0),endpoint(1,0),endpoint(2,1))
    value = raw[next(iter(word))]
    assert value == -1
    return [N,len(raw),int(value)]


def partitions(n, largest):
    if n == 0:
        yield ()
    for x in range(min(largest,n),0,-1):
        for p in partitions(n-x,x):
            yield (x,)+p


def endpoint_table(k):
    from collections import Counter, defaultdict
    length = (k+1)*(N+k+1)
    target = (N+k+1,)*(k+1) + (0,)*(2-k)
    counts = defaultdict(F)
    dimension = 0
    for p in partitions(length,length):
        # Frobenius formula on three indeterminates.
        coeff = {(0,0,0):1}
        for j in p:
            after = defaultdict(int)
            for (x,y,z), val in coeff.items():
                for key in ((x+j,y,z),(x,y+j,z),(x,y,z+j)):
                    after[key] += val
            coeff = after
        def character(shape):
            return sum(epsilon(t)*coeff.get(tuple(shape[i]-i+t[i] for i in range(3)),0)
                       for t in permutations(range(3)))
        den = 1
        for j,m in Counter(p).items():
            den *= j**m*factorial(m)
        weight = F(character(target)**2,den)
        dimension += weight*3**len(p)
        for shape in partitions(length,length):
            if len(shape) <= 3:
                padded = shape+(0,)*(3-len(shape))
                counts[padded] += weight*character(padded)
    rows = []
    for (a,b,c), m in counts.items():
        assert m >= 0 and m.denominator == 1
        if m:
            d = (a-b+1)*(a-c+2)*(b-c+1)//2
            rows.append([[a,b,c],int(m),int(m)*d,a>(k+1)*N])
    assert sum(r[2] for r in rows) == dimension
    return dict(flavours=k,level=2*length,dimension=int(dimension),
                guaranteed=sum(r[2] for r in rows if r[3]), shapes=rows)


def rank_three_stabilization():
    global N, units
    previous = N, units
    try:
        N = 3
        units = tuple(product(range(N),repeat=2))
        colour.cache_clear()
        rows = [stabilization(meson([7]*i),i) for i in (1,2)]
        assert all(r['empty_action'] and r['empty_products'] for r in rows)
        return rows, relative_witness()
    finally:
        N, units = previous
        colour.cache_clear()


def run():
    stabilizations, witness_three = rank_three_stabilization()
    m = meson([7,7,1])
    pair = mul(meson([1],1,4),meson([7],3,2))
    return dict(
        meson=squares(m,1,2),
        mixed_flavour=squares(meson([7,1],other=1),2,1),
        two_antifields=squares(meson([7,1],3,4),2,1),
        joined_pair=squares(pair,2,1),
        empty=relative_checks(pair),
        stabilization=stabilizations,
        relative_witness=[relative_witness(),witness_three],
        endpoint=[endpoint_table(1),endpoint_table(2)],
        conjugation=conjugation(),
        integral=berezin(),
    )


if __name__ == '__main__':
    parser = ArgumentParser()
    parser.add_argument('--write', action='store_true')
    args = parser.parse_args()
    data = run()
    text = json.dumps(data,indent=2)+'\n'
    path = Path(__file__).with_suffix('.json')
    if args.write:
        path.write_text(text)
    else:
        assert path.read_text() == text
    print('Raw curvature', [r['raw_square']['count'] for r in data['meson'][1:]],
          'stabilization defects', [r['discrepancy']['count'] for r in data['stabilization']],
          'Berezin outputs', [r['image']['count'] for r in data['integral']])

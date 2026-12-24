import sys,types
def M(n,s):
 m=types.ModuleType(n);sys.modules[n]=m;exec(s,m.__dict__);return m
flint=M('flint',"from sympy.polys.rings import ring\nfrom sympy import QQ\nclass C:\n @staticmethod\n def get(names):\n  obj=C()\n  obj.rr,*obj.gg=ring(names,QQ)\n  return obj\n def gens(self):return self.gg\n def constant(self,k):return self.rr(k)\n def from_dict(self,d):return self.rr.from_dict(d)\nfrom sympy.polys.rings import PolyElement\nPolyElement.total_degree=lambda p:max((sum(m) for m in p),default=0)\nfmpq=QQ\nfmpq_mpoly_ctx=C\nfrom sympy.polys.rings import PolyElement\n_orig_diff=PolyElement.diff\nPolyElement.derivative=lambda p,i:_orig_diff(p,p.ring.gens[i])\n_orig_compose=PolyElement.compose\nPolyElement.compose=lambda p,*a:_orig_compose(p,list(zip(p.ring.gens,a)))\n")
star=M('star',"\"\"\"Exact one-loop triangle functions at positive integer powers in dimension 2q.\n\nFinite vertices 0, 1, z carry powers u, v, w. A = |z|², B = |1-z|²,\nU = log A, V = log B and T = (P01-P10)/(z-zbar) is the unit triangle.\nEvery returned value is p/(A**a B**b D**d) with D = (z-zbar)**2.\n\"\"\"\nfrom collections import namedtuple\nfrom functools import lru_cache\nfrom math import comb, factorial as fac\n\nfrom flint import fmpq as Q, fmpq_mpoly_ctx\n\n\nctx = fmpq_mpoly_ctx.get(('a', 'b', 'u', 'v', 't'))\nA, B, U, V, T = ctx.gens()\nD = (1-A-B)**2 - 4*A*B\nRat = namedtuple('Rat', 'p a b d')\n\n\ndef norm(p, a=0, b=0, d=0):\n    \"\"\"Cancel each possible denominator factor by exact polynomial division.\"\"\"\n    if not p:\n        return Rat(p, 0, 0, 0)\n    if min(a, b, d) < 0:\n        p *= A**max(0, -a) * B**max(0, -b) * D**max(0, -d)\n        a, b, d = max(a, 0), max(b, 0), max(d, 0)\n    out = []\n    for var, n in ((A, a), (B, b), (D, d)):\n        while n:\n            quotient, remainder = divmod(p, var)\n            if remainder:\n                break\n            p = quotient\n            n -= 1\n        out.append(n)\n    return Rat(p, *out)\n\n\ndef seed(q):\n    \"\"\"All three finite powers equal q-1. Invert about z and take Gaussian moments.\"\"\"\n    n = q-3\n    result = ctx.constant(0)\n    for j in range(n+1):\n        coefficient = Q(comb(n, j)*fac(q+n-1)*fac(q-3-j), fac(q+n-1-j)*fac(q-2)**2)\n        for k in range(n-j+1):\n            for l in range(n-j-k+1):\n                m = n-j-k-l\n                beta = Q(fac(j+l+m)*fac(j+k+m), fac(2*j+k+l+2*m+1))\n                result += coefficient * comb(n-j, k) * comb(n-j-k, l) * (-1)**m * A**k * B**l * beta\n    return norm(result, q-2, q-2)\n\n\ndef partial(value, axis):\n    \"\"\"Return the A or B derivative with a predictable common denominator.\"\"\"\n    p, a, b, d = value\n    x, y, logx, logy, r = (A, B, U, V, a) if axis == 0 else (B, A, V, U, b)\n    numerator = (x*p.derivative(axis) + p.derivative(2+axis) - r*p)*D - d*x*D.derivative(axis)*p\n    numerator += p.derivative(4)*(x*(1+y-x)*T + 2*x*logx + (1-x-y)*logy)\n    return Rat(numerator, a + (axis == 0), b + (axis == 1), d+1)\n\n\n@lru_cache(None)\ndef star(q, u, v, w):\n    \"\"\"Evaluate the convergent star with measure d^(2q)x/pi^q.\"\"\"\n    t = 2*q-u-v-w\n    if q < 2 or max(u, v, w, t) >= q or min(u, v, w) <= 0:\n        raise ValueError('Expected positive convergent powers below q.')\n    if q == 2:\n        return Rat(T, 0, 0, 0)\n    if u == v == w == q-1:\n        return seed(q)\n    if t == q-1:\n        if w < q-1:\n            p, a, b, d = star(q, u, v, t)\n            # Kelvin inversion at z followed by rescaling the hubs to unit distance.\n            return norm(p.compose(B, A, V, U, T), b+u+w-q, a+v+w-q, d)\n        # Kelvin inversion at 0. The substitution is A -> 1/A and B -> B/A.\n        p, a, b, d = star(q, t, v, w)\n        p = p.compose(A, B, -U, V-U, T)\n        degree = int(p.total_degree())\n        r = ctx.from_dict({(degree-int(i)-int(j)+int(m), j, k, l, m): c\n                           for (i, j, k, l, m), c in p.terms()})\n        return norm(r, degree+w-a-b-2*d, b, d)\n    # Differentiate with respect to one squared separation. Each step\n    # raises the dimension by two and both incident powers by one.\n    if min(u, w) >= 2 and v <= q-2:\n        value = star(q-1, u-1, v, w-1)\n        r, a, b, d = partial(value, 0)\n        return norm(-r*Q(1, (u-1)*(w-1)), a, b, d)\n    if min(v, w) >= 2 and u <= q-2:\n        value = star(q-1, u, v-1, w-1)\n        r, a, b, d = partial(value, 1)\n        return norm(-r*Q(1, (v-1)*(w-1)), a, b, d)\n    if min(u, v) < 2 or w > q-2:\n        raise ArithmeticError('No lower-dimensional triangle for these powers.')\n    value = star(q-1, u-1, v-1, w)\n    p, a, b, d = value\n    # Homogeneity supplies the derivative with respect to the hub separation.\n    r = (partial(value, 0).p + partial(value, 1).p - (q+1-u-v-w)*D*p) * Q(1, (u-1)*(v-1))\n    return norm(r, a, b, d+1)\n")
boundary=M('boundary',"\"\"\"Circular finite parts for the normalized integral of a z derivative.\n\nboundary(i,j,k,l,r,n,p,q) integrates d^2 z / pi times the derivative of\n    z^i (z-1)^j b^k (b-1)^l (z-b)^(-r) F^n Lx^p Ly^q\nwith b=conjugate(z), F=P01-P10=4iD, Lx=log|z|^2, Ly=log|1-z|^2.\nDelete |Im z| < delta, |z| < eps, |z-1| < eps and |z| > 1/eps, then\ntake the constant term first in delta, then in eps. All results are rational.\nThe integer powers i,j,k,l may be negative. The powers r,n,p,q are nonnegative.\n\"\"\"\nfrom fractions import Fraction\nfrom functools import lru_cache\nfrom math import comb\nfrom operator import index\n\n_ZERO = Fraction(0)\n\n\n@lru_cache(maxsize=None)\ndef _series(j, h, a):\n    \"\"\"Expandable coefficient list for (1-x)^j Li2(x)^h log(1-x)^a.\"\"\"\n    return [Fraction(int(h == a == 0))]\n\n\ndef _coeff(j, h, a, m):\n    \"\"\"Use (1-x) d/dx. The only term at the same m lowers h.\"\"\"\n    if m < h+a or (h == a == 0 and 0 <= j < m):\n        return _ZERO\n    row = _series(j, h, a)\n    while len(row) <= m:\n        u = len(row)\n        value = (u-1-j)*row[-1]\n        if a:\n            value -= a*_coeff(j, h, a-1, u-1)\n        if h:\n            value += h*(_coeff(j, h-1, a+1, u-1) - _coeff(j, h-1, a+1, u))\n        row.append(value/u)\n    return row[m]\n\n\n@lru_cache(maxsize=None)\ndef _distribute(n, q):\n    return tuple((h, a, (-1)**(n-h)*comb(n,h)*comb(q,a))\n                 for h in range(n+1) for a in range(q+1))\n\n\n@lru_cache(maxsize=131072)\ndef _coefficient(j, l, n, q, u, v):\n    \"\"\"The two dilogarithms enter with opposite signs, the logs with equal signs.\"\"\"\n    if (j,u) > (l,v):\n        return (-1)**n * _coefficient(l,j,n,q,v,u)\n    total = _ZERO\n    for h, a, factor in _distribute(n,q):\n        if h+a <= u and n+q-h-a <= v:\n            x = _coeff(j,h,a,u)\n            if x:\n                y = _coeff(l,n-h,q-a,v)\n                if y:\n                    total += factor*x*y\n    return total\n\n\n@lru_cache(maxsize=65536)\ndef _weights(i,k,r):\n    \"\"\"Twice the averaged contour residue, indexed by the extra z power u.\"\"\"\n    d = r-1-i-k\n    if not r:\n        return ((-i,2),) if i <= 0 and k <= -1 else ()\n    # At radial degree zero the angular integrand is t^(2a-1)/(t^2-1)^r,\n    # a=i+u. Series inside and outside |t|=1 are averaged at the poles.\n    return (tuple((u, (-1)**r * comb(r-1-i-u,r-1))\n                  for u in range(min(-i,d)+1)) +\n            tuple((u, comb(i+u-1,r-1)) for u in range(max(0,r-i),d+1)))\n\n\n@lru_cache(maxsize=131072)\ndef _zero(i,j,k,l,r,n,q):\n    d = r-1-i-k\n    if d < n+q or (i > 0 and k >= 0):\n        return _ZERO\n    # Drop log|z|^2 at the radial constant term. Then\n    # F = 2(Li2(z)-Li2(b)), Ly = log(1-z)+log(1-b).\n    total = _ZERO\n    for u, weight in _weights(i,k,r):\n        c = _coefficient(j,l,n,q,u,d-u)\n        if c:\n            total += weight*c\n    if not total:\n        return _ZERO\n    total *= 1 << n\n    return (-total if (j+l)&1 else total)/2\n\n\ndef parts(i,j,k,l,r,n=0,p=0,q=0):\n    \"\"\"Return the three counterclockwise circle terms (c0, c1, cinf).\"\"\"\n    i,j,k,l,r,n,p,q = map(index,(i,j,k,l,r,n,p,q))\n    if min(r,n,p,q) < 0:\n        raise ValueError('r,n,p,q must be nonnegative')\n    c0 = c1 = cinf = _ZERO\n    if not p:\n        c0 = _zero(i,j,k,l,r,n,q)\n        # z -> 1/z. The reversed orientation cancels the minus in db.\n        # At the constant term Lx vanishes, Ly remains unchanged, F flips.\n        cinf = _zero(r-i-j,j,r-k-l-2,l,r,n,q)\n        if (r+j+l+n)&1:\n            cinf = -cinf\n    if not q:\n        # z -> 1-z. The differential, z-b and F all change sign.\n        c1 = _zero(j,i,l,k,r,n,p)\n        if (1+i+j+k+l+r+n)&1:\n            c1 = -c1\n    return c0,c1,cinf\n\n\n@lru_cache(maxsize=131072)\ndef boundary(i,j,k,l,r,n=0,p=0,q=0):\n    \"\"\"Normalized integral of the z derivative in the stated finite-part order.\"\"\"\n    c0,c1,cinf = parts(i,j,k,l,r,n,p,q)\n    return cinf-c0-c1\n")
combine=M('combine',"\"\"\"Contract an entire K33+e scalar-period sum before the last integration.\"\"\"\nfrom collections import Counter, defaultdict\nfrom fractions import Fraction\nfrom itertools import combinations\nfrom math import factorial, prod\n\nfrom flint import fmpq\n\nfrom star import A, B, D, ctx, norm, star\n\n\ndef topology(edges):\n    \"\"\"Select the added edge as fixed hubs 0 and 1, and find the common third hub z.\"\"\"\n    edges = [tuple(sorted(e)) for e in edges]\n    degrees = Counter(v for e in edges for v in e)\n    if len(set(edges)) != 10 or len(edges) != 10 or sorted(degrees.values()) != [3]*4 + [4]*2:\n        raise ValueError('Expected a simple K33 plus one edge.')\n    hubs = tuple(sorted(v for v in degrees if degrees[v] == 4))\n    remaining = set(degrees)-set(hubs)\n    leaves = sorted(v for v in remaining if all(tuple(sorted((u, v))) in edges for u in hubs))\n    if hubs not in edges or len(leaves) != 3:\n        raise ValueError('The added edge or the three stars are absent.')\n    z, = remaining-set(leaves)\n    arms = tuple(tuple(edges.index(tuple(sorted((v, u)))) for u in (z, *hubs)) for v in leaves)\n    if sorted([edges.index(hubs)] + [j for arm in arms for j in arm]) != list(range(10)):\n        raise ValueError('The star split does not cover the original edges.')\n    # Positivity of beta reduces the convergence test to induced vertex subsets.\n    cuts = []\n    for size in range(3, 6):\n        for subset in combinations(degrees, size):\n            ids = tuple(j for j, (u, v) in enumerate(edges) if u in subset and v in subset)\n            if len(ids) >= size:\n                cuts.append((ids, size-1))\n    return arms, cuts\n\n\ndef aggregate(record):\n    \"\"\"Return the full gamma-weighted polynomial grouped by the three unordered stars.\"\"\"\n    q = int(record['q'])\n    arms, cuts = topology(record['core_edges'])\n    weights = Counter()\n    denominator = int(record['denominator']) * factorial(q-1)\n    if denominator <= 0:\n        raise ValueError('Expected a positive scalar denominator.')\n    for alpha, coefficient in record['terms']:\n        if len(alpha) != 10 or sum(alpha) != 5*q or min(alpha) < 1 or max(alpha) >= q:\n            raise ValueError('Invalid scalar powers.')\n        beta = tuple(q-a for a in alpha)\n        if any(sum(beta[j] for j in ids) >= q*rank for ids, rank in cuts):\n            raise ValueError('A scalar period violates a strict face inequality.')\n        key = tuple(sorted(tuple(beta[j] for j in arm) for arm in arms))\n        weights[key] += int(coefficient) * prod(factorial(n-1) for n in beta)\n    return {key: value for key, value in weights.items() if value}, denominator\n\n\ndef combine(q, weights, denom):\n    \"\"\"Each key consists of three triples in order z,0,1. All weights are integers.\"\"\"\n    stars = sorted({z for triple in weights for z in triple})\n    if not stars:\n        return []\n    parts = {z: star(q, z[1], z[2], z[0]) for z in stars}\n    a, b, d = [max(r[i] for r in parts.values()) for i in (1, 2, 3)]\n    table = {z: p*A**(a-u)*B**(b-v)*D**(d-e) for z, (p, u, v, e) in parts.items()}\n    grouped = defaultdict(lambda: defaultdict(list))\n    for (x, y, z), c in weights.items():\n        grouped[x][y].append((z, c))\n    total = ctx.constant(0)\n    for x, block in grouped.items():\n        first = ctx.constant(0)\n        for y, items in block.items():\n            inner = sum(c*table[z] for z, c in items)\n            first += table[y]*inner\n        total += table[x]*first\n    r = norm(total*fmpq(1, denom), 3*a, 3*b, 3*d)\n    return [[int(i)-r.a, int(j)-r.b, -r.d, int(m), int(k), int(l), str(c)]\n            for (i, j, k, l, m), c in r.p.terms()]\n\n\ndef from_record(record):\n    \"\"\"Rows [m,n,d,k,i,j,c] give c A^m B^n D^d T^k (log A)^i (log B)^j before d^(2q)z/pi^q.\"\"\"\n    return combine(int(record['q']), *aggregate(record))\n\n\ndef plane(q, terms):\n    \"\"\"Yield [i,j,k,l,r,n,p,s,c] for the final complex-plane integral against d²z/pi.\n\n    With b = zbar and F = P01-P10 the term is\n    c z^i (z-1)^j b^k (b-1)^l (z-b)^(-r) F^n (log A)^p (log B)^s.\n    The rows describe a single combined integrand. Separate terms can have poles.\n    \"\"\"\n    scale = Fraction((-1)**(q-1)*factorial(q-1), factorial(2*q-2))\n    for m, n, d, k, i, j, c in terms:\n        yield [m, n, m, n, k-2*d-2*q+2, k, i, j, str(scale*Fraction(c))]\n")
plane=M('plane',"\"\"\"Stokes reduction for a product of three integer-index triangle integrals.\n\nUse b=conj(z), F=P01-P10, X=log|z|^2, Y=log|z-1|^2.\nA row i,j,k,l,r,n,p,q,c integrates\n    c z^i (z-1)^j b^k (b-1)^l (z-b)^(-r) F^n X^p Y^q\nagainst plane area divided by pi. Keep the constant term of the thin\nhorizontal strip cutoff first, then the three circular cutoffs.\n\"\"\"\nfrom collections import defaultdict\nfrom functools import lru_cache\nfrom fractions import Fraction as Q\nfrom math import comb\n\nfrom boundary import boundary\n\n\ndef choose(a, t):\n    return comb(a,t) if a >= 0 else (-1)**t * comb(t-a-1,t)\n\n\n@lru_cache(None)\ndef split(i,j):\n    \"\"\"Polynomial and principal parts of z^i(z-1)^j.\"\"\"\n    if j == 0 or (i == 0 and j < 0):\n        return ((i, j, 1),)\n    out = []\n    # Principal parts at zero and one.\n    for t in range(-i):\n        out.append((i+t, 0, (-1)**((j+t)%2)*choose(j,t)))\n    for t in range(-j):\n        out.append((0, j+t, choose(i,t)))\n    for t in range(i+j+1):\n        out.append((i+j-t, 0, (-1)**t*choose(j,t)))\n    return tuple(v for v in out if v[2])\n\n\n@lru_cache(None)\ndef divisions(i,j,k,l,r):\n    \"\"\"Separate pure diagonal poles and an ordinary tensor product.\"\"\"\n    out = defaultdict(int)\n    def add(a,b,h,t,v):\n        # (z-s)^a, (b-s)^h with s specified by b and all other b factors unchanged.\n        for m,d,e in split(0 if b else a, a if b else 0):\n            for u,w,f in split(k+(0 if b else h), l+(h if b else 0)):\n                out[m,d,u,w,t] += v*e*f\n    if r <= 0:\n        for t in range(1-r):\n            for a,b,c in split(i-r-t,j):\n                for u,w,f in split(k+t,l):\n                    out[a,b,u,w,0] += (-1)**t*comb(-r,t)*c*f\n    else:\n        for a,b,c in split(i,j):\n            power, hub = a+b, int(b!=0)\n            # Taylor jet at z=b.\n            for t in range(r if power < 0 else min(r,power+1)):\n                add(0, hub, power-t, r-t, c*choose(power,t))\n            # At the finite pole, expand (z-b)^(-r) in z-s.\n            if power < 0:\n                for t in range(-power):\n                    add(power+t, hub, -r-t, 0, c*(-1)**r*comb(r-1+t,t))\n            # Polynomial division at infinity in powers of z-s.\n            for t in range(power-r+1):\n                add(power-r-t, hub, t, 0, c*comb(r-1+t,t))\n    return tuple((key,v) for key,v in out.items() if v)\n\n\ndef derivative(n,p,q):\n    \"\"\"Factors in the z derivative of F^n X^p Y^q.\"\"\"\n    if n:\n        yield 0,-1,n-1,p+1,q,n\n        yield -1,0,n-1,p,q+1,-n\n    if p:\n        yield -1,0,n,p-1,q,p\n    if q:\n        yield 0,-1,n,p,q-1,q\n\n\ndef reduce_plane(rows):\n    # Every differentiation of a transcendental factor reduces weight by one.\n    levels = [defaultdict(int) for _ in range(11)]\n    def put(i,j,k,l,r,n,p,q,v):\n        if v:\n            level = levels[2*n+p+q]\n            for key,w in divisions(i,j,k,l,r):\n                level[key+(n,p,q)] += v*w\n    for i,j,k,l,r,n,p,q,c in rows:\n        if min(n,p,q)<0 or n+p+q>6:\n            raise ValueError('Expected a product of at most three triangle factors')\n        put(i,j,k,l,r,n,p,q,Q(c))\n    rational = Q()\n    ordinary, diagonal = defaultdict(int), defaultdict(int)\n    for level in reversed(levels):\n        while level:\n            (i,j,k,l,r,n,p,q),v = level.popitem()\n            if not v:\n                continue\n            if r:\n                assert not (i or j)\n                if r > 1:\n                    c = v/(r-1)\n                    rational -= c*boundary(0,0,k,l,r-1,n,p,q)\n                    for a,b,m,x,y,w in derivative(n,p,q):\n                        put(a,b,k,l,r-1,m,x,y,c*w)\n                elif not n%2:\n                    # Reflect z and b. (R(b)-R(z))/(2(z-b)) has no diagonal pole.\n                    if k or l:\n                        for key,u in divisions(0,0,k,l,1):\n                            if not key[-1]:\n                                level[key+(n,p,q)] += v*u/2\n                        for key,u in divisions(k,l,0,0,1):\n                            if not key[-1]:\n                                level[key+(n,p,q)] -= v*u/2\n                elif n == 1 or k < 0 or l < 0:\n                    diagonal[(k,l,n,p,q)] += v\n                else:\n                    # Only the cubic F term with polynomial coefficient remains.\n                    # Tangential differentiation kills (z-b)^(-1).\n                    h,d = (k+1,0) if l==0 else (0,l+1)\n                    c = v/(h+d)\n                    rational += c*(boundary(0,0,h,d,1,n,p,q)+boundary(h,d,0,0,1,n,p,q))\n                    for a,b,m,x,y,w in derivative(n,p,q):\n                        put(a,b,h,d,1,m,x,y,-c*w)\n                        put(a+h,b+d,0,0,1,m,x,y,-c*w)\n                continue\n            if -1 in (i,j):\n                if -1 in (k,l):\n                    ordinary[(i,j,k,l,n,p,q)] += v\n                    continue\n                i,j,k,l = k,l,i,j\n                v *= (-1)**n\n            a,b = (i+1,0) if j==0 else (0,j+1)\n            c = v/(a+b)\n            rational += c*boundary(a,b,k,l,0,n,p,q)\n            for u,t,m,x,y,w in derivative(n,p,q):\n                put(a+u,b+t,k,l,0,m,x,y,-c*w)\n    return rational, {k:v for k,v in ordinary.items() if v}, {k:v for k,v in diagonal.items() if v}\n\n\ndef evaluate(reduction):\n    \"\"\"Return coefficients, refusing any residual diagonal functional.\"\"\"\n    from ordinary import labels\n    rational, ordinary, diagonal = reduction\n    if diagonal:\n        raise ArithmeticError(f\"Residual diagonal integrals {diagonal}\")\n    result = defaultdict(int)\n    result[\"1\"] = rational\n    for key, value in ordinary.items():\n        if key[4] == 3:\n            raise ArithmeticError(\"An unexpected cubic ordinary residue remains\")\n        for word, multiplier in labels(*key).items():\n            result[word] += value*multiplier\n    result = {word: str(v) for word,v in sorted(result.items()) if v}\n    if not set(result) <= {\"1\",\"z3\",\"z5\",\"z3*z3\"}:\n        raise ArithmeticError(\"Unexpected period\")\n    return result\n")
ordinary=M('ordinary',"T={\n(0,0,2):('z3',[4,0,0,0]),(0,1,1):('z3',[0,-2,-2,0]),(0,2,0):('z3',[0,0,0,4]),(1,0,0):('z3',[0,-6,6,0]),\n(1,0,2):('z5',[0,-20,20,0]),(1,1,1):('z5',[0,-10,10,0]),(1,2,0):('z5',[0,-20,20,0]),(2,0,0):('z5',[-40,-20,-20,-40]),\n(2,0,1):('z3*z3',[-24,-24,-24,0]),(2,1,0):('z3*z3',[0,-24,-24,-24])}\ndef labels(i,j,k,l,n,p,q):\n assert (i,j) in [(-1,0),(0,-1)] and (k,l) in [(-1,0),(0,-1)]\n z,vals=T.get((n,p,q),('',[0]*4))\n v=vals[2*(i==0)+(k==0)]\n return {z:v} if v else {}\n")
EXT=dict([[[0,0,4],[{"z5":"48"},{},{},{}]],[[0,1,3],[{"z5":"12"},{"z5":"-12"},{"z5":"-12"},{}]],[[0,2,2],[{"z5":"8"},{"z5":"-8"},{"z5":"-8"},{"z5":"8"}]],[[0,3,1],[{},{"z5":"-12"},{"z5":"-12"},{"z5":"12"}]],[[0,4,0],[{},{},{},{"z5":"48"}]],[[1,0,3],[{},{},{},{}]],[[1,1,2],[{},{"z3*z3":"-24"},{"z3*z3":"24"},{}]],[[1,2,1],[{},{"z3*z3":"-24"},{"z3*z3":"24"},{}]],[[1,3,0],[{},{},{},{}]],[[2,0,2],[{"z7":"-126"},{"z7":"-112"},{"z7":"-112"},{"z7":"-224"}]],[[2,1,1],[{"z7":"-112"},{"z7":"-105"},{"z7":"-105"},{"z7":"-112"}]],[[2,2,0],[{"z7":"-224"},{"z7":"-112"},{"z7":"-112"},{"z7":"-126"}]],[[3,0,0],[{},{"z7":"63"},{"z7":"-63"},{}]]].copy()) if False else {tuple(k):v for k,v in [[[0,0,4],[{"z5":"48"},{},{},{}]],[[0,1,3],[{"z5":"12"},{"z5":"-12"},{"z5":"-12"},{}]],[[0,2,2],[{"z5":"8"},{"z5":"-8"},{"z5":"-8"},{"z5":"8"}]],[[0,3,1],[{},{"z5":"-12"},{"z5":"-12"},{"z5":"12"}]],[[0,4,0],[{},{},{},{"z5":"48"}]],[[1,0,3],[{},{},{},{}]],[[1,1,2],[{},{"z3*z3":"-24"},{"z3*z3":"24"},{}]],[[1,2,1],[{},{"z3*z3":"-24"},{"z3*z3":"24"},{}]],[[1,3,0],[{},{},{},{}]],[[2,0,2],[{"z7":"-126"},{"z7":"-112"},{"z7":"-112"},{"z7":"-224"}]],[[2,1,1],[{"z7":"-112"},{"z7":"-105"},{"z7":"-105"},{"z7":"-112"}]],[[2,2,0],[{"z7":"-224"},{"z7":"-112"},{"z7":"-112"},{"z7":"-126"}]],[[3,0,0],[{},{"z7":"63"},{"z7":"-63"},{}]]]}
EXT.update({tuple(k):v for k,v in [[[0,0,5],[{},{},{},{}]],[[0,1,4],[{"z3*z3":"48"},{},{},{}]],[[0,2,3],[{"z3*z3":"24"},{"z3*z3":"-24"},{"z3*z3":"-24"},{}]],[[0,3,2],[{},{"z3*z3":"-24"},{"z3*z3":"-24"},{"z3*z3":"24"}]],[[0,4,1],[{},{},{},{"z3*z3":"48"}]],[[0,5,0],[{},{},{},{}]],[[1,0,4],[{},{"z7":"-336"},{"z7":"336"},{}]],[[1,1,3],[{},{"z7":"-168"},{"z7":"168"},{}]],[[1,2,2],[{},{"z7":"-168"},{"z7":"168"},{}]],[[1,3,1],[{},{"z7":"-168"},{"z7":"168"},{}]],[[1,4,0],[{},{"z7":"-336"},{"z7":"336"},{}]],[[2,0,3],[{"z3*z5":"-384"},{"z3*z5":"-384"},{"z3*z5":"-384"},{}]],[[2,1,2],[{"z3*z5":"-384"},{"z3*z5":"-384"},{"z3*z5":"-384"},{"z3*z5":"-384"}]],[[2,2,1],[{"z3*z5":"-384"},{"z3*z5":"-384"},{"z3*z5":"-384"},{"z3*z5":"-384"}]],[[2,3,0],[{},{"z3*z5":"-384"},{"z3*z5":"-384"},{"z3*z5":"-384"}]],[[3,0,0],[{},{"z7":"63"},{"z7":"-63"},{}]],[[3,0,1],[{},{},{},{}]],[[3,1,0],[{},{},{},{}]],[[4,0,0],[{"z3*z3*z3":"768","z9":"-2992/3"},{"z3*z3*z3":"384","z9":"-1496/3"},{"z3*z3*z3":"384","z9":"-1496/3"},{"z3*z3*z3":"768","z9":"-2992/3"}]]]})
old_labels=ordinary.labels
def elabels(i,j,k,l,n,p,q):
 if (n,p,q) in EXT:return {x:Fraction(y) for x,y in EXT[n,p,q][2*(i==0)+(k==0)].items()}
 return old_labels(i,j,k,l,n,p,q)
ordinary.labels=elabels

from fractions import Fraction
from math import factorial,prod
from itertools import combinations,permutations
from collections import Counter
def gen(q,m):
 G=tuple(sorted(tuple(combinations(range(3),2))[:m]+tuple((i,j) for i in range(3) for j in range(3,6))))
 rows=[(q*(k-1),[i for i,(x,y) in enumerate(G) if x in S and y in S]) for k in range(2,6) for S in combinations(range(6),k)]
 arms=tuple(tuple(G.index((i,v)) for i in (2,0,1)) for v in range(3,6))
 ex=tuple(G.index(e) if e in G else None for e in ((0,2),(1,2)))
 au=[]
 for p in permutations(range(3)):
  for r in permutations(range(3,6)):
   f=p+r
   gg=[tuple(sorted((f[x],f[y]))) for x,y in G]
   if set(gg)==set(G):au.append(tuple(G.index(e) for e in gg))
 def powers(n,t,cap):
  if not n:
   if not t:yield ()
   return
  for x in range(max(1,t-(n-1)*cap),min(cap,t-n+1)+1):
   for z in powers(n-1,t-x,cap):yield (x,)+z
 for a in powers(len(G),(len(G)-5)*q,q-1):
  if a!=min(tuple(a[i] for i in pp) for pp in au):continue
  b=tuple(q-v for v in a)
  if any(sum(b[i] for i in idx)>=t for t,idx in rows):continue
  vv=tuple(sorted(tuple(b[i] for i in row) for row in arms))
  fac=prod(factorial(x-1) for x in b)
  rr=combine.combine(q,{vv:fac},factorial(q-1))
  d,e=(b[i] if i is not None else 0 for i in ex)
  rr=[[u-d,v-e,*rest] for u,v,*rest in rr]
  R=plane.reduce_plane(combine.plane(q,rr))
  ds=tuple(sum(b[i] for i,ed in enumerate(G) if x in ed)-2*q for x in range(3))
  yield G,a,ds,R

def corrected(R):
 rat,N,D=R
 extra=[]
 for (k,l,n,u,v),c in D.items():
    assert n==3 and u==v==0 and ((k<0 and l==0) or(l<0 and k==0)),D
    if min(k,l)==-1:
      u,v=(1,0) if k==-1 else(0,1)
      rat+=c*boundary.boundary(0,0,0,0,1,3,u,v)
      pref=c/2
      A=B=0
    else:
      A,B=(k+1,0) if k else (0,l+1)
      pref=c/(A+B)
      rat+=pref*(boundary.boundary(0,0,A,B,1,3,0,0)+boundary.boundary(A,B,0,0,1,3,0,0))
      u=v=0
    extra.append((0,-1,A,B-1,0,2,u+1,v,3*pref))
    extra.append((-1,0,A-1,B,0,2,u,v+1,-3*pref))
 ar,M,check=plane.reduce_plane(extra)
 assert not check
 C=Counter({'1':rat+ar})
 for key,c in list(N.items())+list(M.items()):
    for x,w in ordinary.labels(*key).items():C[x]+=c*w
 return {k:str(v) for k,v in sorted(C.items()) if v}
def at(G,a,q,perm):
 b=[q-v for v in a]
 arms=[tuple(G.index((i,v)) for i in (perm[2],perm[0],perm[1])) for v in range(3,6)]
 d,e=[b[G.index(tuple(sorted((perm[2],j))))] if tuple(sorted((perm[2],j))) in G else 0 for j in perm[:2]]
 vv=tuple(sorted(tuple(b[i] for i in arm) for arm in arms))
 fac=prod(factorial(x-1) for x in b)
 rr=[[m-d,n-e,*rest] for m,n,*rest in combine.combine(q,{vv:fac},factorial(q-1))]
 return corrected(plane.reduce_plane(combine.plane(q,rr)))

P64={'z53':Fraction(-6912,5),'z2*z2*z2*z2':Fraction(928*6**4,2625),'z3*z5':Fraction(-2592)}
assert boundary.boundary(0,0,0,0,1,4,0,0)==0
def corrected4(R,with_base=False):
 rat,N,D=R
 rows=[]
 base=Fraction(0)
 remaining=Counter()
 def derivativeJ(a,b,u,v,c):  # primitive c zbar^a(zbar-1)^b X^uY^v
    nonlocal rat
    rat+=c*(boundary.boundary(0,0,a,b,1,3,u,v)+boundary.boundary(a,b,0,0,1,3,u,v))
    rows.append((0,-1,a,b-1,0,2,u+1,v,3*c))
    rows.append((-1,0,a-1,b,0,2,u,v+1,-3*c))
 for (k,l,n,u,v),c in D.items():
    assert n==3 and 0<=u+v<=1 and ((k<0 and l==0) or(l<0 and k==0)),D
    if u+v==0:remaining[k,l]+=c;continue
    if min(k,l)==-1:
       pole=0 if k else 1
       log=0 if u else 1
       PU=u+(pole==0);PV=v+(pole==1)
       derivativeJ(0,0,PU,PV,c/4)
       if pole!=log:base+=c/4 if pole==0 else -c/4
    else:
       a,b=(k+1,0) if k else (0,l+1)
       pref=c/(a+b)
       derivativeJ(a,b,u,v,pref)
       is0=bool(u)
       for A,B,cc in plane.split(a-is0,b-(not is0)):
          remaining[A,B]-=2*cc*pref
       rows.append((-1,0,a-1,b,0,3,0,0,pref) if is0 else (0,-1,a,b-1,0,3,0,0,pref))
 for (k,l),c in remaining.items():
    if min(k,l)==-1:
      derivativeJ(0,0,int(k==-1),int(l==-1),c/2)
    else:
      a,b=(k+1,0) if k else (0,l+1)
      derivativeJ(a,b,0,0,c/(a+b))
 ar,M,check=plane.reduce_plane(rows)
 assert not check
 C=Counter({'1':rat+ar})
 for key,c in list(N.items())+list(M.items()):
    for x,w in ordinary.labels(*key).items():C[x]+=c*w
 for x,c in P64.items():C[x]+=base*c
 r={k:str(v) for k,v in sorted(C.items()) if v}
 return (r,base) if with_base else r

def at4(G,a,q,perm,wt=True):
 b=[q-v for v in a]
 arms=[tuple(G.index((i,v)) for i in (perm[2],perm[0],perm[1])) for v in range(3,7)]
 d,e=[b[G.index(tuple(sorted((perm[2],j))))] if tuple(sorted((perm[2],j))) in G else 0 for j in perm[:2]]
 vt=tuple(tuple(b[i] for i in arm) for arm in arms)
 fac=Fraction(prod(factorial(x-1) for x in b),factorial(q-1))
 pp=star.ctx.constant(1)
 sA=sB=sD=0
 for w,u,v in vt:
   val,aa,bb,dd=star.star(q,u,v,w)
   pp*=val
   sA+=aa
   sB+=bb
   sD+=dd
 r=star.norm(pp*fac,sA+d,sB+e,sD)
 rr=[[int(i)-r.a,int(j)-r.b,-r.d,int(z),int(x),int(y),str(c)] for (i,j,x,y,z),c in r.p.terms()]
 return corrected4(plane.reduce_plane(combine.plane(q,rr)),wt)

def gen4(q,m):
 G=tuple(sorted(tuple(combinations(range(3),2))[:m]+tuple((i,j) for i in range(3) for j in range(3,7))))
 rows=[(q*(k-1),[i for i,(x,y) in enumerate(G) if x in S and y in S]) for k in range(2,7) for S in combinations(range(7),k)]
 au=[]
 for p in permutations(range(3)):
  for r in permutations(range(3,7)):
   f=p+r
   gg=[tuple(sorted((f[x],f[y]))) for x,y in G]
   if set(gg)==set(G):au.append(tuple(G.index(e) for e in gg))
 def powers(n,t,cap):
  if not n:
   if not t:yield ()
   return
  for x in range(max(1,t-(n-1)*cap),min(cap,t-n+1)+1):
   for z in powers(n-1,t-x,cap):yield (x,)+z
 for a in powers(len(G),(len(G)-6)*q,q-1):
  if a!=min(tuple(a[i] for i in pp) for pp in au):continue
  b=tuple(q-v for v in a)
  if any(sum(b[i] for i in idx)>=t for t,idx in rows):continue
  yield G,a


EXT.update({tuple(k):v for k,v in [[[5,0,0],[{},{"z11":"-517533","z2*z2*z2*z5":"-27648/7","z2*z2*z7":"41472/5","z2*z9":"311040","z533":"6912"},{"z11":"517533","z2*z2*z2*z5":"27648/7","z2*z2*z7":"-41472/5","z2*z9":"-311040","z533":"-6912"},{}]],[[4,0,1],[{"z3*z7":"9072","z5*z5":"-10080"},{"z3*z7":"9072","z5*z5":"-10080"},{"z3*z7":"9072","z5*z5":"-10080"},{}]],[[4,1,0],[{},{"z3*z7":"9072","z5*z5":"-10080"},{"z3*z7":"9072","z5*z5":"-10080"},{"z3*z7":"9072","z5*z5":"-10080"}]],[[4,0,2],[{"z11":"-2203122/5","z2*z2*z2*z5":"-110592/35","z2*z2*z7":"165888/25","z2*z9":"248832","z3*z3*z5":"18432","z533":"27648/5"},{"z11":"-2548144/5","z2*z2*z2*z5":"-18432/5","z2*z2*z7":"193536/25","z2*z9":"290304","z3*z3*z5":"18432","z533":"32256/5"},{"z11":"-2548144/5","z2*z2*z2*z5":"-18432/5","z2*z2*z7":"193536/25","z2*z9":"290304","z3*z3*z5":"18432","z533":"32256/5"},{"z11":"-5096288/5","z2*z2*z2*z5":"-36864/5","z2*z2*z7":"387072/25","z2*z9":"580608","z3*z3*z5":"36864","z533":"64512/5"}]],[[4,1,1],[{"z11":"-2548144/5","z2*z2*z2*z5":"-18432/5","z2*z2*z7":"193536/25","z2*z9":"290304","z3*z3*z5":"18432","z533":"32256/5"},{"z11":"-544131","z2*z2*z2*z5":"-27648/7","z2*z2*z7":"41472/5","z2*z9":"311040","z3*z3*z5":"18432","z533":"6912"},{"z11":"-544131","z2*z2*z2*z5":"-27648/7","z2*z2*z7":"41472/5","z2*z9":"311040","z3*z3*z5":"18432","z533":"6912"},{"z11":"-2548144/5","z2*z2*z2*z5":"-18432/5","z2*z2*z7":"193536/25","z2*z9":"290304","z3*z3*z5":"18432","z533":"32256/5"}]],[[4,2,0],[{"z11":"-5096288/5","z2*z2*z2*z5":"-36864/5","z2*z2*z7":"387072/25","z2*z9":"580608","z3*z3*z5":"36864","z533":"64512/5"},{"z11":"-2548144/5","z2*z2*z2*z5":"-18432/5","z2*z2*z7":"193536/25","z2*z9":"290304","z3*z3*z5":"18432","z533":"32256/5"},{"z11":"-2548144/5","z2*z2*z2*z5":"-18432/5","z2*z2*z7":"193536/25","z2*z9":"290304","z3*z3*z5":"18432","z533":"32256/5"},{"z11":"-2203122/5","z2*z2*z2*z5":"-110592/35","z2*z2*z7":"165888/25","z2*z9":"248832","z3*z3*z5":"18432","z533":"27648/5"}]],[[3,0,2],[{},{"z3*z3*z3":"192","z9":"-748/3"},{"z3*z3*z3":"-192","z9":"748/3"},{}]],[[3,1,1],[{},{"z3*z3*z3":"96","z9":"-374/3"},{"z3*z3*z3":"-96","z9":"374/3"},{}]],[[3,2,0],[{},{"z3*z3*z3":"192","z9":"-748/3"},{"z3*z3*z3":"-192","z9":"748/3"},{}]],[[3,0,3],[{},{},{},{}]],[[3,1,2],[{},{"z3*z7":"4536","z5*z5":"-5040"},{"z3*z7":"-4536","z5*z5":"5040"},{}]],[[3,2,1],[{},{"z3*z7":"4536","z5*z5":"-5040"},{"z3*z7":"-4536","z5*z5":"5040"},{}]],[[3,3,0],[{},{},{},{}]],[[2,0,4],[{"z3*z3*z3":"-384","z9":"-5968/3"},{"z9":"-2592"},{"z9":"-2592"},{"z9":"-5184"}]],[[2,1,3],[{"z3*z3*z3":"-384","z9":"-5812/3"},{"z3*z3*z3":"-192","z9":"-6716/3"},{"z3*z3*z3":"-192","z9":"-6716/3"},{"z9":"-2592"}]],[[2,2,2],[{"z3*z3*z3":"-256","z9":"-19400/9"},{"z3*z3*z3":"-320","z9":"-18184/9"},{"z3*z3*z3":"-320","z9":"-18184/9"},{"z3*z3*z3":"-256","z9":"-19400/9"}]],[[2,3,1],[{"z9":"-2592"},{"z3*z3*z3":"-192","z9":"-6716/3"},{"z3*z3*z3":"-192","z9":"-6716/3"},{"z3*z3*z3":"-384","z9":"-5812/3"}]],[[2,4,0],[{"z9":"-5184"},{"z9":"-2592"},{"z9":"-2592"},{"z3*z3*z3":"-384","z9":"-5968/3"}]],[[1,0,5],[{},{},{},{}]],[[1,1,4],[{},{"z3*z5":"-768"},{"z3*z5":"768"},{}]],[[1,2,3],[{},{"z3*z5":"-768"},{"z3*z5":"768"},{}]],[[1,3,2],[{},{"z3*z5":"-768"},{"z3*z5":"768"},{}]],[[1,4,1],[{},{"z3*z5":"-768"},{"z3*z5":"768"},{}]],[[1,5,0],[{},{},{},{}]],[[0,0,6],[{"z7":"1440"},{},{},{}]],[[0,1,5],[{"z7":"480"},{"z7":"-240"},{"z7":"-240"},{}]],[[0,2,4],[{"z7":"288"},{"z7":"-192"},{"z7":"-192"},{"z7":"96"}]],[[0,3,3],[{"z7":"144"},{"z7":"-216"},{"z7":"-216"},{"z7":"144"}]],[[0,4,2],[{"z7":"96"},{"z7":"-192"},{"z7":"-192"},{"z7":"288"}]],[[0,5,1],[{},{"z7":"-240"},{"z7":"-240"},{"z7":"480"}]],[[0,6,0],[{},{},{},{"z7":"1440"}]]]})
def corrected5(R,with_base=False):
 rat,N,D=R
 B=Fraction(0)
 add=Counter(D)
 rows=[]
 def prim(A,B,u,v,n,c):
    nonlocal rat
    rat+=c*(boundary.boundary(0,0,A,B,1,n,u,v)+boundary.boundary(A,B,0,0,1,n,u,v))
    rows.append((0,-1,A,B-1,0,n-1,u+1,v,n*c))
    rows.append((-1,0,A-1,B,0,n-1,u,v+1,-n*c))
 while add:
    k,l,n,u,v=max(add,key=lambda x:x[-2]+x[-1])
    c=add.pop((k,l,n,u,v))
    if not c:continue
    assert n in (3,5) and (u+v<=2 if n==3 else u+v==0)
    if min(k,l)<-1 or min(k,l)>=0:
       A,L=(k+1,0) if k or (k==0 and l==0) else(0,l+1)
       inv=c/(A+L)
       prim(A,L,u,v,n,inv)
       for i,e in enumerate((u,v)):
        if not e:continue
        Z,W=A-(i==0),L-(i==1)
        du,dv=u-(i==0),v-(i==1)
        for J,K,cc in plane.split(Z,W):
         add[J,K,n,du,dv]-=2*cc*e*inv
        rows.append((-int(i==0),-int(i==1),Z,W,0,n,du,dv,e*inv))
    else:
       i=int(l==-1)
       inv=c/(2*(1+u+v))
       prim(0,0,u+(i==0),v+(i==1),n,inv)
       e=v if not i else -u
       if not e:continue
       assert n==3
       p,r=u-i,v-(1-i)
       if p+r==0:
          B+=e*inv
       else:
          assert (p,r) in ((1,0),(0,1))
          # Logged bare moment and boundary both vanish by symmetry/decay.
          rows.append((-p,-r,-p,-r,0,4,0,0,-e*inv/4))
 ar,M,check=plane.reduce_plane(rows)
 assert not check
 C=Counter({'1':rat+ar})
 for key,c in list(N.items())+list(M.items()):
    for x,w in ordinary.labels(*key).items():C[x]+=c*w
 for x,c in P64.items():C[x]+=B*c
 r={k:str(v) for k,v in sorted(C.items()) if v}
 return (r,B) if with_base else r

def at5(G,a,q,perm,n=5,wt=True):
 b=[q-v for v in a]
 arms=[tuple(G.index((i,v)) for i in (perm[2],perm[0],perm[1])) for v in range(3,3+n)]
 d,e=[b[G.index(tuple(sorted((perm[2],j))))] if tuple(sorted((perm[2],j))) in G else 0 for j in perm[:2]]
 vt=tuple(tuple(b[i] for i in arm) for arm in arms)
 fac=Fraction(prod(factorial(x-1) for x in b),factorial(q-1))
 pp=star.ctx.constant(1)
 sA=sB=sD=0
 for w,u,v in vt:
   val,aa,bb,dd=star.star(q,u,v,w)
   pp*=val
   sA+=aa;sB+=bb;sD+=dd
 r=star.norm(pp*fac,sA+d,sB+e,sD)
 rr=[[int(i)-r.a,int(j)-r.b,-r.d,int(z),int(x),int(y),str(c)] for (i,j,x,y,z),c in r.p.terms()]
 return corrected5(plane.reduce_plane(combine.plane(q,rr)),wt)

def gen5(q,m):
 G=tuple(sorted(tuple(combinations(range(3),2))[:m]+tuple((i,j) for i in range(3) for j in range(3,8))))
 rows=[(q*(k-1),[i for i,(x,y) in enumerate(G) if x in S and y in S]) for k in range(2,8) for S in combinations(range(8),k)]
 au=[]
 for p in permutations(range(3)):
  for r in permutations(range(3,8)):
   f=p+r
   gg=[tuple(sorted((f[x],f[y]))) for x,y in G]
   if set(gg)==set(G):au.append(tuple(G.index(e) for e in gg))
 def powers(n,t,cap):
  if not n:
   if not t:yield ()
   return
  for x in range(max(1,t-(n-1)*cap),min(cap,t-n+1)+1):
   for z in powers(n-1,t-x,cap):yield (x,)+z
 for a in powers(len(G),(len(G)-7)*q,q-1):
  if a!=min(tuple(a[i] for i in pp) for pp in au):continue
  b=tuple(q-v for v in a)
  if any(sum(b[i] for i in idx)>=t for t,idx in rows):continue
  yield G,a

G,a=next(gen4(3,2))
assert at4(G,a,3,(0,1,2))==at5(G,a,3,(0,1,2),4)
G,a=next(gen4(2,0))
assert at4(G,a,2,(0,1,2))==at5(G,a,2,(0,1,2),4)

def G5(m):
 return tuple(sorted(tuple(combinations(range(3),2))[:m]+tuple((i,j) for i in range(3) for j in range(3,8))))
def face5(G,a,q):
 assert sum(a)==q*(len(G)-7) and min(a)>0 and max(a)<q
 b=[q-v for v in a]
 for n in range(2,8):
   for S in combinations(range(8),n):
     assert sum(x for x,(i,j) in zip(b,G) if i in S and j in S)<q*(n-1),(S,G,a)
def check(m,q,a,want,k):
 G=G5(m)
 face5(G,a,q)
 assert all(at5(G,a,q,p)==(want,k) for p in permutations(range(3)))
 print("exact five-star all orientations",m,q,a,want,flush=True)
check(2,4,(3,2,3,3,3,3,3,3,3,3,3,3,1,1,1,1,1),{
 '1':'-90994966603/2397403008000',
 'z2*z2*z2*z2':'94118459828/11802415625',
 'z3':'30566075530583/1398485088000',
 'z3*z3':'2629331/216000',
 'z3*z5':'-6633265937/161861700',
 'z3*z7':'-378/11',
 'z5':'-399639960581/15538723200',
 'z5*z5':'420/11',
 'z53':'-1622732066/67442375',
 'z7':'-2231201/105600',
 'z9':'-17719/10780'},Fraction(811366033,46616169600))

check(3,4,(3,3,3,3,3,3,3,3,3,3,3,3,3,1,1,1,1,1),{
 '1':'-195131641/588453465600',
 'z11':'172511/360',
 'z2*z2*z2*z2':'4763230153618/144847828125',
 'z2*z2*z2*z5':'128/35',
 'z2*z2*z7':'-192/25',
 'z2*z9':'-288',
 'z3':'343001988409/1716322608000',
 'z3*z3':'24149/7290',
 'z3*z3*z3':'20/3',
 'z3*z5':'-737552352389/3972969000',
 'z3*z7':'-3349/20',
 'z5':'-123523493033/95351256000',
 'z5*z5':'3349/18',
 'z53':'-82124657821/827701875',
 'z533':'-32/5',
 'z7':'-221719/51840',
 'z9':'-22689293/1587600'},Fraction(82124657821,1144215072000))

import sys
if "--rank" in sys.argv:
    from sympy import Matrix
    basis=('1','z3','z5','z3*z3','z7','z3*z5','P64','z9','z3*z3*z3','Om10','CW11')
    A=[[3,3,3,3,3,3,3,3,3,3,3,3,3,1,1,1,1,1],[3,3,3,3,3,3,3,3,3,3,3,3,2,1,1,1,1,2],[3,3,3,3,3,3,3,3,3,3,3,3,1,1,1,1,1,3],[3,3,3,3,3,3,2,3,3,3,3,3,2,1,1,1,1,3],[3,3,3,3,3,3,3,3,3,3,3,2,2,1,1,1,2,2],[3,3,3,3,3,3,3,3,3,3,3,2,1,1,1,1,2,3],[3,3,3,3,3,3,2,3,3,3,3,2,3,1,1,1,2,2],[3,3,3,3,3,3,2,3,3,3,3,2,2,1,1,1,2,3],[3,3,3,3,3,3,3,3,3,3,3,1,1,1,1,1,3,3],[3,3,3,3,3,3,2,3,3,3,3,1,2,1,1,1,3,3],[3,3,3,3,3,3,1,3,3,3,3,1,3,1,1,1,3,3]]
    known=[["-195131641/588453465600","343001988409/1716322608000","-123523493033/95351256000","24149/7290","-221719/51840","32/81","82124657821/1144215072000","-22689293/1587600","20/3","-3349/180","-1/1080"],["23454073/294226732800","-5616760493/171632260800","1299817261/9535125600","-1711/7290","1379/5184","-8/405","88135963/114421507200","4115/10584","-4/15","7/90","0"],["-106602151/1176906931200","-858841816361/3432645216000","96598004857/190702512000","26423/58320","-19817/20736","16/81","22114469191/2288430144000","222493/352800","-4/5","-217/360","0"],["12373/247665600","-86587369/722358000","3694451/13377000","-28/135","49/240","0","381491/120393000","43007/66150","-8/15","0","0"],["7401533/1176906931200","68119248451/3432645216000","-4460733587/190702512000","-11999/116640","17087/103680","-2/81","-1922054531/2288430144000","61841/1058400","0","7/72","0"],["1530379/53495769600","659501161/31205865600","-7445267/1733659200","-1355/23328","4043/51840","-8/405","-344977/2600488800","377/26460","0","1/36","0"],["-76211/2724321600","321278371/15891876000","-29779543/588588000","179/4320","-7/192","0","-5768743/14126112000","-43007/529200","1/15","0","0"],["-121211/5448643200","59394473/15891876000","-2791021/147147000","47/2160","-7/480","0","679181/5297292000","-13/1225","0","0","0"],["-7613281/90531302400","670171441/10561985280","24935/117355392","-361/58320","-35311/103680","16/81","4713781/7041323520","-1391/70560","0","1/72","0"],["73343/3962649600","621188791/11557728000","863363/40131000","-653/8640","7/960","0","20015861/69346368000","-4381/793800","0","0","0"],["113447/5448643200","229188437/7945938000","311527649/1765764000","-241/1080","21/320","0","123389933/190702512000","-194749/1587600","1/15","0","0"]]
    mat=[]
    for a,want in zip(A,known):
        a=tuple(a)
        G=G5(3)
        face5(G,a,4)
        vals,p=at5(G,a,4,(0,1,2))
        r=Counter({k:Fraction(v) for k,v in vals.items()})
        r['P64']=p
        r['Om10']=Fraction(r['z3*z7'],9)
        r['CW11']=Fraction(r['z533'],6912)
        assert r['z5*z5']==-10*r['Om10']
        assert r['z11']==-517533*r['CW11']
        assert r['z2*z2*z2*z5']==-Fraction(27648,7)*r['CW11']
        assert r['z2*z2*z7']==Fraction(41472,5)*r['CW11']
        assert r['z2*z9']==311040*r['CW11']
        assert r['z53']==p*P64['z53']
        assert r['z2*z2*z2*z2']==p*P64['z2*z2*z2*z2']
        r['z3*z5']-=p*P64['z3*z5']
        row=[r[k] for k in basis]
        assert row==list(map(Fraction,want)),(a,row,want)
        mat.append(row)
    det=Matrix(mat).det()
    assert det==Fraction(1700563792957,544850675489141654814720000000000000)
    print("five-star full-hub q4 formal rank 11; determinant",det)

import sys
if "--rank-two" in sys.argv:
    from sympy import Matrix
    basis=('1','z3','z5','z3*z3','z7','z3*z5','P64','z9','z3*z3*z3','Om10','CW11')
    A=[[3,2,3,3,3,3,3,3,3,3,3,3,1,1,1,1,1],[3,2,3,3,3,3,3,3,3,3,3,2,1,1,1,1,2],[3,3,3,3,3,3,3,3,3,3,3,2,1,1,1,1,1],[3,2,3,3,3,3,3,3,3,3,3,1,1,1,1,1,3],[3,3,3,3,3,3,3,3,3,3,3,1,1,1,1,1,2],[3,2,3,3,3,3,2,3,3,3,3,3,1,1,1,1,2],[3,2,3,3,3,3,2,3,3,3,3,2,1,1,1,1,3],[3,3,3,3,3,3,2,3,3,3,3,1,1,1,1,1,3],[3,2,3,3,3,3,1,3,3,3,3,3,1,1,1,1,3],[3,2,3,3,3,3,3,3,3,3,2,2,1,1,1,2,2],[3,2,2,1,1,1,1,2,3,3,3,3,3,3,3,3,3]]
    known=[["-90994966603/2397403008000","30566075530583/1398485088000","-399639960581/15538723200","2629331/216000","-2231201/105600","62/15","811366033/46616169600","-17719/10780","0","-42/11","0"],["26590715861/5884534656000","-8454789785593/3432645216000","597019084799/190702512000","-9493067/5832000","623077/259200","-164/405","-764704511/286053768000","65767/264600","0","49/90","0"],["23454073/147113366400","-5616760493/85816130400","1299817261/4767562800","-1711/3645","1379/2592","-16/405","88135963/57210753600","4115/5292","-8/15","7/45","0"],["2140778599/326918592000","-601661957791/190702512000","46091344879/10594584000","-124421/108000","4081/4800","0","30157571/10594584000","-442/3675","0","0","0"],["12373/123832800","-86587369/361179000","3694451/6688500","-56/135","49/120","0","381491/60196500","43007/33075","-16/15","0","0"],["217535809147/92471258880000","101993574837433/53941567680000","-1253408799451/599350752000","51979267/58320000","-51348157/28512000","797/2025","2543469293/1798052256000","-25337/207900","0","-301/990","0"],["118208693/52540488000","-9107509043/15324309000","15335111203/13621608000","-2446367/5832000","-66241/518400","76/405","-66956797/326918592000","221/5600","0","49/360","0"],["220127/2724321600","308284519/7945938000","1001591/98098000","-49/540","7/120","0","-2012839/5297292000","52/1225","0","0","0"],["-408377897953/9247125888000","6839392762877/5394156768000","16125730877/299675376000","3139937/5832000","-5249251/1425600","458/405","2027132413/1798052256000","-68393/831600","0","-91/1980","0"],["-128564263/261534873600","272480693153/762810048000","-5252714279/10594584000","2063/14400","-7/64","0","-3133421/10594584000","143/14700","0","0","0"],["14495007811/5884534656000","-37779048998351/3432645216000","-1138755860191/38140502400","43522733/5832000","4723921/129600","-268/405","-6435425459/228843014400","5789209/317520","-176/15","2593/180","1/1080"]]
    mat=[]
    for a,want in zip(A,known):
        a=tuple(a)
        G=G5(2)
        face5(G,a,4)
        vals,p=at5(G,a,4,(0,1,2))
        r=Counter({k:Fraction(v) for k,v in vals.items()})
        r['P64']=p
        r['Om10']=Fraction(r['z3*z7'],9)
        r['CW11']=Fraction(r['z533'],6912)
        assert r['z5*z5']==-10*r['Om10']
        assert r['z11']==-517533*r['CW11']
        assert r['z2*z2*z2*z5']==-Fraction(27648,7)*r['CW11']
        assert r['z2*z2*z7']==Fraction(41472,5)*r['CW11']
        assert r['z2*z9']==311040*r['CW11']
        assert r['z53']==p*P64['z53']
        assert r['z2*z2*z2*z2']==p*P64['z2*z2*z2*z2']
        r['z3*z5']-=p*P64['z3*z5']
        row=[r[k] for k in basis]
        assert row==list(map(Fraction,want)),(a,row,want)
        mat.append(row)
    det=Matrix(mat).det()
    assert det==Fraction(7734959749,1974776935219200000000000000)
    print("five-star two-hub-edge q4 formal rank 11; determinant",det)

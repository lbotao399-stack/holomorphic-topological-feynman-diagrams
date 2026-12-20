import sys,types
def M(n,s):
 m=types.ModuleType(n);sys.modules[n]=m;exec(s,m.__dict__);return m
flint=M('flint',"from sympy.polys.rings import ring\nfrom sympy import QQ\nclass C:\n @staticmethod\n def get(names):\n  obj=C()\n  obj.rr,*obj.gg=ring(names,QQ)\n  return obj\n def gens(self):return self.gg\n def constant(self,k):return self.rr(k)\n def from_dict(self,d):return self.rr.from_dict(d)\nfrom sympy.polys.rings import PolyElement\nPolyElement.total_degree=lambda p:max((sum(m) for m in p),default=0)\nfmpq=QQ\nfmpq_mpoly_ctx=C\nfrom sympy.polys.rings import PolyElement\n_orig_diff=PolyElement.diff\nPolyElement.derivative=lambda p,i:_orig_diff(p,p.ring.gens[i])\n_orig_compose=PolyElement.compose\nPolyElement.compose=lambda p,*a:_orig_compose(p,list(zip(p.ring.gens,a)))\n")
star=M('star',"\"\"\"Exact one-loop triangle functions at positive integer powers in dimension 2q.\n\nFinite vertices 0, 1, z carry powers u, v, w. A = |z|², B = |1-z|²,\nU = log A, V = log B and T = (P01-P10)/(z-zbar) is the unit triangle.\nEvery returned value is p/(A**a B**b D**d) with D = (z-zbar)**2.\n\"\"\"\nfrom collections import namedtuple\nfrom functools import lru_cache\nfrom math import comb, factorial as fac\n\nfrom flint import fmpq as Q, fmpq_mpoly_ctx\n\n\nctx = fmpq_mpoly_ctx.get(('a', 'b', 'u', 'v', 't'))\nA, B, U, V, T = ctx.gens()\nD = (1-A-B)**2 - 4*A*B\nRat = namedtuple('Rat', 'p a b d')\n\n\ndef norm(p, a=0, b=0, d=0):\n    \"\"\"Cancel each possible denominator factor by exact polynomial division.\"\"\"\n    if not p:\n        return Rat(p, 0, 0, 0)\n    if min(a, b, d) < 0:\n        p *= A**max(0, -a) * B**max(0, -b) * D**max(0, -d)\n        a, b, d = max(a, 0), max(b, 0), max(d, 0)\n    out = []\n    for var, n in ((A, a), (B, b), (D, d)):\n        while n:\n            quotient, remainder = divmod(p, var)\n            if remainder:\n                break\n            p = quotient\n            n -= 1\n        out.append(n)\n    return Rat(p, *out)\n\n\ndef seed(q):\n    \"\"\"All three finite powers equal q-1. Invert about z and take Gaussian moments.\"\"\"\n    n = q-3\n    result = ctx.constant(0)\n    for j in range(n+1):\n        coefficient = Q(comb(n, j)*fac(q+n-1)*fac(q-3-j), fac(q+n-1-j)*fac(q-2)**2)\n        for k in range(n-j+1):\n            for l in range(n-j-k+1):\n                m = n-j-k-l\n                beta = Q(fac(j+l+m)*fac(j+k+m), fac(2*j+k+l+2*m+1))\n                result += coefficient * comb(n-j, k) * comb(n-j-k, l) * (-1)**m * A**k * B**l * beta\n    return norm(result, q-2, q-2)\n\n\ndef partial(value, axis):\n    \"\"\"Return the A or B derivative with a predictable common denominator.\"\"\"\n    p, a, b, d = value\n    x, y, logx, logy, r = (A, B, U, V, a) if axis == 0 else (B, A, V, U, b)\n    numerator = (x*p.derivative(axis) + p.derivative(2+axis) - r*p)*D - d*x*D.derivative(axis)*p\n    numerator += p.derivative(4)*(x*(1+y-x)*T + 2*x*logx + (1-x-y)*logy)\n    return Rat(numerator, a + (axis == 0), b + (axis == 1), d+1)\n\n\n@lru_cache(None)\ndef star(q, u, v, w):\n    \"\"\"Evaluate the convergent star with measure d^(2q)x/pi^q.\"\"\"\n    t = 2*q-u-v-w\n    if q < 2 or max(u, v, w, t) >= q or min(u, v, w) <= 0:\n        raise ValueError('Expected positive convergent powers below q.')\n    if q == 2:\n        return Rat(T, 0, 0, 0)\n    if u == v == w == q-1:\n        return seed(q)\n    if t == q-1:\n        if w < q-1:\n            p, a, b, d = star(q, u, v, t)\n            # Kelvin inversion at z followed by rescaling the hubs to unit distance.\n            return norm(p.compose(B, A, V, U, T), b+u+w-q, a+v+w-q, d)\n        # Kelvin inversion at 0. The substitution is A -> 1/A and B -> B/A.\n        p, a, b, d = star(q, t, v, w)\n        p = p.compose(A, B, -U, V-U, T)\n        degree = int(p.total_degree())\n        r = ctx.from_dict({(degree-int(i)-int(j)+int(m), j, k, l, m): c\n                           for (i, j, k, l, m), c in p.terms()})\n        return norm(r, degree+w-a-b-2*d, b, d)\n    # Differentiate with respect to one squared separation. Each step\n    # raises the dimension by two and both incident powers by one.\n    if min(u, w) >= 2 and v <= q-2:\n        value = star(q-1, u-1, v, w-1)\n        r, a, b, d = partial(value, 0)\n        return norm(-r*Q(1, (u-1)*(w-1)), a, b, d)\n    if min(v, w) >= 2 and u <= q-2:\n        value = star(q-1, u, v-1, w-1)\n        r, a, b, d = partial(value, 1)\n        return norm(-r*Q(1, (v-1)*(w-1)), a, b, d)\n    if min(u, v) < 2 or w > q-2:\n        raise ArithmeticError('No lower-dimensional triangle for these powers.')\n    value = star(q-1, u-1, v-1, w)\n    p, a, b, d = value\n    # Homogeneity supplies the derivative with respect to the hub separation.\n    r = (partial(value, 0).p + partial(value, 1).p - (q+1-u-v-w)*D*p) * Q(1, (u-1)*(v-1))\n    return norm(r, a, b, d+1)\n")
boundary=M('boundary',"\"\"\"Circular finite parts for the normalized integral of a z derivative.\n\nboundary(i,j,k,l,r,n,p,q) integrates d^2 z / pi times the derivative of\n    z^i (z-1)^j b^k (b-1)^l (z-b)^(-r) F^n Lx^p Ly^q\nwith b=conjugate(z), F=P01-P10=4iD, Lx=log|z|^2, Ly=log|1-z|^2.\nDelete |Im z| < delta, |z| < eps, |z-1| < eps and |z| > 1/eps, then\ntake the constant term first in delta, then in eps. All results are rational.\nThe integer powers i,j,k,l may be negative. The powers r,n,p,q are nonnegative.\n\"\"\"\nfrom fractions import Fraction\nfrom functools import lru_cache\nfrom math import comb\nfrom operator import index\n\n_ZERO = Fraction(0)\n\n\n@lru_cache(maxsize=None)\ndef _series(j, h, a):\n    \"\"\"Expandable coefficient list for (1-x)^j Li2(x)^h log(1-x)^a.\"\"\"\n    return [Fraction(int(h == a == 0))]\n\n\ndef _coeff(j, h, a, m):\n    \"\"\"Use (1-x) d/dx. The only term at the same m lowers h.\"\"\"\n    if m < h+a or (h == a == 0 and 0 <= j < m):\n        return _ZERO\n    row = _series(j, h, a)\n    while len(row) <= m:\n        u = len(row)\n        value = (u-1-j)*row[-1]\n        if a:\n            value -= a*_coeff(j, h, a-1, u-1)\n        if h:\n            value += h*(_coeff(j, h-1, a+1, u-1) - _coeff(j, h-1, a+1, u))\n        row.append(value/u)\n    return row[m]\n\n\n@lru_cache(maxsize=None)\ndef _distribute(n, q):\n    return tuple((h, a, (-1)**(n-h)*comb(n,h)*comb(q,a))\n                 for h in range(n+1) for a in range(q+1))\n\n\n@lru_cache(maxsize=131072)\ndef _coefficient(j, l, n, q, u, v):\n    \"\"\"The two dilogarithms enter with opposite signs, the logs with equal signs.\"\"\"\n    if (j,u) > (l,v):\n        return (-1)**n * _coefficient(l,j,n,q,v,u)\n    total = _ZERO\n    for h, a, factor in _distribute(n,q):\n        if h+a <= u and n+q-h-a <= v:\n            x = _coeff(j,h,a,u)\n            if x:\n                y = _coeff(l,n-h,q-a,v)\n                if y:\n                    total += factor*x*y\n    return total\n\n\n@lru_cache(maxsize=65536)\ndef _weights(i,k,r):\n    \"\"\"Twice the averaged contour residue, indexed by the extra z power u.\"\"\"\n    d = r-1-i-k\n    if not r:\n        return ((-i,2),) if i <= 0 and k <= -1 else ()\n    # At radial degree zero the angular integrand is t^(2a-1)/(t^2-1)^r,\n    # a=i+u. Series inside and outside |t|=1 are averaged at the poles.\n    return (tuple((u, (-1)**r * comb(r-1-i-u,r-1))\n                  for u in range(min(-i,d)+1)) +\n            tuple((u, comb(i+u-1,r-1)) for u in range(max(0,r-i),d+1)))\n\n\n@lru_cache(maxsize=131072)\ndef _zero(i,j,k,l,r,n,q):\n    d = r-1-i-k\n    if d < n+q or (i > 0 and k >= 0):\n        return _ZERO\n    # Drop log|z|^2 at the radial constant term. Then\n    # F = 2(Li2(z)-Li2(b)), Ly = log(1-z)+log(1-b).\n    total = _ZERO\n    for u, weight in _weights(i,k,r):\n        c = _coefficient(j,l,n,q,u,d-u)\n        if c:\n            total += weight*c\n    if not total:\n        return _ZERO\n    total *= 1 << n\n    return (-total if (j+l)&1 else total)/2\n\n\ndef parts(i,j,k,l,r,n=0,p=0,q=0):\n    \"\"\"Return the three counterclockwise circle terms (c0, c1, cinf).\"\"\"\n    i,j,k,l,r,n,p,q = map(index,(i,j,k,l,r,n,p,q))\n    if min(r,n,p,q) < 0:\n        raise ValueError('r,n,p,q must be nonnegative')\n    c0 = c1 = cinf = _ZERO\n    if not p:\n        c0 = _zero(i,j,k,l,r,n,q)\n        # z -> 1/z. The reversed orientation cancels the minus in db.\n        # At the constant term Lx vanishes, Ly remains unchanged, F flips.\n        cinf = _zero(r-i-j,j,r-k-l-2,l,r,n,q)\n        if (r+j+l+n)&1:\n            cinf = -cinf\n    if not q:\n        # z -> 1-z. The differential, z-b and F all change sign.\n        c1 = _zero(j,i,l,k,r,n,p)\n        if (1+i+j+k+l+r+n)&1:\n            c1 = -c1\n    return c0,c1,cinf\n\n\n@lru_cache(maxsize=131072)\ndef boundary(i,j,k,l,r,n=0,p=0,q=0):\n    \"\"\"Normalized integral of the z derivative in the stated finite-part order.\"\"\"\n    c0,c1,cinf = parts(i,j,k,l,r,n,p,q)\n    return cinf-c0-c1\n")
combine=M('combine',"\"\"\"Contract an entire K33+e scalar-period sum before the last integration.\"\"\"\nfrom collections import Counter, defaultdict\nfrom fractions import Fraction\nfrom itertools import combinations\nfrom math import factorial, prod\n\nfrom flint import fmpq\n\nfrom star import A, B, D, ctx, norm, star\n\n\ndef topology(edges):\n    \"\"\"Select the added edge as fixed hubs 0 and 1, and find the common third hub z.\"\"\"\n    edges = [tuple(sorted(e)) for e in edges]\n    degrees = Counter(v for e in edges for v in e)\n    if len(set(edges)) != 10 or len(edges) != 10 or sorted(degrees.values()) != [3]*4 + [4]*2:\n        raise ValueError('Expected a simple K33 plus one edge.')\n    hubs = tuple(sorted(v for v in degrees if degrees[v] == 4))\n    remaining = set(degrees)-set(hubs)\n    leaves = sorted(v for v in remaining if all(tuple(sorted((u, v))) in edges for u in hubs))\n    if hubs not in edges or len(leaves) != 3:\n        raise ValueError('The added edge or the three stars are absent.')\n    z, = remaining-set(leaves)\n    arms = tuple(tuple(edges.index(tuple(sorted((v, u)))) for u in (z, *hubs)) for v in leaves)\n    if sorted([edges.index(hubs)] + [j for arm in arms for j in arm]) != list(range(10)):\n        raise ValueError('The star split does not cover the original edges.')\n    # Positivity of beta reduces the convergence test to induced vertex subsets.\n    cuts = []\n    for size in range(3, 6):\n        for subset in combinations(degrees, size):\n            ids = tuple(j for j, (u, v) in enumerate(edges) if u in subset and v in subset)\n            if len(ids) >= size:\n                cuts.append((ids, size-1))\n    return arms, cuts\n\n\ndef aggregate(record):\n    \"\"\"Return the full gamma-weighted polynomial grouped by the three unordered stars.\"\"\"\n    q = int(record['q'])\n    arms, cuts = topology(record['core_edges'])\n    weights = Counter()\n    denominator = int(record['denominator']) * factorial(q-1)\n    if denominator <= 0:\n        raise ValueError('Expected a positive scalar denominator.')\n    for alpha, coefficient in record['terms']:\n        if len(alpha) != 10 or sum(alpha) != 5*q or min(alpha) < 1 or max(alpha) >= q:\n            raise ValueError('Invalid scalar powers.')\n        beta = tuple(q-a for a in alpha)\n        if any(sum(beta[j] for j in ids) >= q*rank for ids, rank in cuts):\n            raise ValueError('A scalar period violates a strict face inequality.')\n        key = tuple(sorted(tuple(beta[j] for j in arm) for arm in arms))\n        weights[key] += int(coefficient) * prod(factorial(n-1) for n in beta)\n    return {key: value for key, value in weights.items() if value}, denominator\n\n\ndef combine(q, weights, denom):\n    \"\"\"Each key consists of three triples in order z,0,1. All weights are integers.\"\"\"\n    stars = sorted({z for triple in weights for z in triple})\n    if not stars:\n        return []\n    parts = {z: star(q, z[1], z[2], z[0]) for z in stars}\n    a, b, d = [max(r[i] for r in parts.values()) for i in (1, 2, 3)]\n    table = {z: p*A**(a-u)*B**(b-v)*D**(d-e) for z, (p, u, v, e) in parts.items()}\n    grouped = defaultdict(lambda: defaultdict(list))\n    for (x, y, z), c in weights.items():\n        grouped[x][y].append((z, c))\n    total = ctx.constant(0)\n    for x, block in grouped.items():\n        first = ctx.constant(0)\n        for y, items in block.items():\n            inner = sum(c*table[z] for z, c in items)\n            first += table[y]*inner\n        total += table[x]*first\n    r = norm(total*fmpq(1, denom), 3*a, 3*b, 3*d)\n    return [[int(i)-r.a, int(j)-r.b, -r.d, int(m), int(k), int(l), str(c)]\n            for (i, j, k, l, m), c in r.p.terms()]\n\n\ndef from_record(record):\n    \"\"\"Rows [m,n,d,k,i,j,c] give c A^m B^n D^d T^k (log A)^i (log B)^j before d^(2q)z/pi^q.\"\"\"\n    return combine(int(record['q']), *aggregate(record))\n\n\ndef plane(q, terms):\n    \"\"\"Yield [i,j,k,l,r,n,p,s,c] for the final complex-plane integral against d²z/pi.\n\n    With b = zbar and F = P01-P10 the term is\n    c z^i (z-1)^j b^k (b-1)^l (z-b)^(-r) F^n (log A)^p (log B)^s.\n    The rows describe a single combined integrand. Separate terms can have poles.\n    \"\"\"\n    scale = Fraction((-1)**(q-1)*factorial(q-1), factorial(2*q-2))\n    for m, n, d, k, i, j, c in terms:\n        yield [m, n, m, n, k-2*d-2*q+2, k, i, j, str(scale*Fraction(c))]\n")
plane=M('plane',"\"\"\"Stokes reduction for a product of three integer-index triangle integrals.\n\nUse b=conj(z), F=P01-P10, X=log|z|^2, Y=log|z-1|^2.\nA row i,j,k,l,r,n,p,q,c integrates\n    c z^i (z-1)^j b^k (b-1)^l (z-b)^(-r) F^n X^p Y^q\nagainst plane area divided by pi. Keep the constant term of the thin\nhorizontal strip cutoff first, then the three circular cutoffs.\n\"\"\"\nfrom collections import defaultdict\nfrom functools import lru_cache\nfrom fractions import Fraction as Q\nfrom math import comb\n\nfrom boundary import boundary\n\n\ndef choose(a, t):\n    return comb(a,t) if a >= 0 else (-1)**t * comb(t-a-1,t)\n\n\n@lru_cache(None)\ndef split(i,j):\n    \"\"\"Polynomial and principal parts of z^i(z-1)^j.\"\"\"\n    if j == 0 or (i == 0 and j < 0):\n        return ((i, j, 1),)\n    out = []\n    # Principal parts at zero and one.\n    for t in range(-i):\n        out.append((i+t, 0, (-1)**((j+t)%2)*choose(j,t)))\n    for t in range(-j):\n        out.append((0, j+t, choose(i,t)))\n    for t in range(i+j+1):\n        out.append((i+j-t, 0, (-1)**t*choose(j,t)))\n    return tuple(v for v in out if v[2])\n\n\n@lru_cache(128)\ndef divisions(i,j,k,l,r):\n    \"\"\"Separate pure diagonal poles and an ordinary tensor product.\"\"\"\n    out = defaultdict(int)\n    def add(a,b,h,t,v):\n        # (z-s)^a, (b-s)^h with s specified by b and all other b factors unchanged.\n        for m,d,e in split(0 if b else a, a if b else 0):\n            for u,w,f in split(k+(0 if b else h), l+(h if b else 0)):\n                out[m,d,u,w,t] += v*e*f\n    if r <= 0:\n        for t in range(1-r):\n            for a,b,c in split(i-r-t,j):\n                for u,w,f in split(k+t,l):\n                    out[a,b,u,w,0] += (-1)**t*comb(-r,t)*c*f\n    else:\n        for a,b,c in split(i,j):\n            power, hub = a+b, int(b!=0)\n            # Taylor jet at z=b.\n            for t in range(r if power < 0 else min(r,power+1)):\n                add(0, hub, power-t, r-t, c*choose(power,t))\n            # At the finite pole, expand (z-b)^(-r) in z-s.\n            if power < 0:\n                for t in range(-power):\n                    add(power+t, hub, -r-t, 0, c*(-1)**r*comb(r-1+t,t))\n            # Polynomial division at infinity in powers of z-s.\n            for t in range(power-r+1):\n                add(power-r-t, hub, t, 0, c*comb(r-1+t,t))\n    return tuple((key,v) for key,v in out.items() if v)\n\n\ndef derivative(n,p,q):\n    \"\"\"Factors in the z derivative of F^n X^p Y^q.\"\"\"\n    if n:\n        yield 0,-1,n-1,p+1,q,n\n        yield -1,0,n-1,p,q+1,-n\n    if p:\n        yield -1,0,n,p-1,q,p\n    if q:\n        yield 0,-1,n,p,q-1,q\n\n\ndef reduce_plane(rows, divided=False):\n    # Every differentiation of a transcendental factor reduces weight by one.\n    levels = [defaultdict(int) for _ in range(21)]\n    def put(i,j,k,l,r,n,p,q,v):\n        if v and 2*n+p+q>=GRADE:\n            level = levels[2*n+p+q]\n            for key,w in divisions(i,j,k,l,r):\n                level[key+(n,p,q)] += v*w\n    for i,j,k,l,r,n,p,q,c in rows:\n        if min(n,p,q)<0 or n+p+q>11:\n            raise ValueError('Expected a product of at most three triangle factors')\n        c=c if isinstance(c,int) else Q(c)\n        if divided:\n            if 2*n+p+q>=GRADE:levels[2*n+p+q][(i,j,k,l,r,n,p,q)]+=c\n        else:put(i,j,k,l,r,n,p,q,c)\n    rational = Q()\n    ordinary, diagonal = defaultdict(int), defaultdict(int)\n    for idx,level in enumerate(reversed(levels)):\n        print('Reducing plane weight',len(levels)-idx-1,len(level),flush=True)\n        while level:\n            (i,j,k,l,r,n,p,q),v = level.popitem()\n            if not v:\n                continue\n            if r:\n                assert not (i or j)\n                if r > 1:\n                    c = Q(v)/(r-1)\n                    rational -= c*boundary(0,0,k,l,r-1,n,p,q)\n                    for a,b,m,x,y,w in derivative(n,p,q):\n                        put(a,b,k,l,r-1,m,x,y,c*w)\n                elif not n%2:\n                    # Reflect z and b. (R(b)-R(z))/(2(z-b)) has no diagonal pole.\n                    if k or l:\n                        for key,u in divisions(0,0,k,l,1):\n                            if not key[-1]:\n                                level[key+(n,p,q)] += Q(v*u,2)\n                        for key,u in divisions(k,l,0,0,1):\n                            if not key[-1]:\n                                level[key+(n,p,q)] -= Q(v*u,2)\n                elif n == 1 or k < 0 or l < 0:\n                    diagonal[(k,l,n,p,q)] += v\n                else:\n                    # Only the cubic F term with polynomial coefficient remains.\n                    # Tangential differentiation kills (z-b)^(-1).\n                    h,d = (k+1,0) if l==0 else (0,l+1)\n                    c = Q(v)/(h+d)\n                    rational += c*(boundary(0,0,h,d,1,n,p,q)+boundary(h,d,0,0,1,n,p,q))\n                    for a,b,m,x,y,w in derivative(n,p,q):\n                        put(a,b,h,d,1,m,x,y,-c*w)\n                        put(a+h,b+d,0,0,1,m,x,y,-c*w)\n                continue\n            if -1 in (i,j):\n                if -1 in (k,l):\n                    ordinary[(i,j,k,l,n,p,q)] += v\n                    continue\n                i,j,k,l = k,l,i,j\n                v *= (-1)**n\n            a,b = (i+1,0) if j==0 else (0,j+1)\n            c = Q(v)/(a+b)\n            rational += c*boundary(a,b,k,l,0,n,p,q)\n            for u,t,m,x,y,w in derivative(n,p,q):\n                put(a+u,b+t,k,l,0,m,x,y,-c*w)\n    return rational, {k:v for k,v in ordinary.items() if v}, {k:v for k,v in diagonal.items() if v}\n\n\ndef evaluate(reduction):\n    \"\"\"Return coefficients, refusing any residual diagonal functional.\"\"\"\n    from ordinary import labels\n    rational, ordinary, diagonal = reduction\n    if diagonal:\n        raise ArithmeticError(f\"Residual diagonal integrals {diagonal}\")\n    result = defaultdict(int)\n    result[\"1\"] = rational\n    for key, value in ordinary.items():\n        if key[4] == 3:\n            raise ArithmeticError(\"An unexpected cubic ordinary residue remains\")\n        for word, multiplier in labels(*key).items():\n            result[word] += value*multiplier\n    result = {word: str(v) for word,v in sorted(result.items()) if v}\n    if not set(result) <= {\"1\",\"z3\",\"z5\",\"z3*z3\"}:\n        raise ArithmeticError(\"Unexpected period\")\n    return result\n")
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
 fac=Fraction(prod(factorial(x-1) for x in b)*factorial(max(DELTA-1,0)),factorial(q-1))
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
 fac=Fraction(prod(factorial(x-1) for x in b)*factorial(max(DELTA-1,0)),factorial(q-1))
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


def correction_coeffs(R):
 rat,N,D=R
 lib=Counter()
 add=Counter(D)
 while add:
    k,l,n,u,v=max(add,key=lambda x:x[-2]+x[-1])
    c=add.pop((k,l,n,u,v))
    if not c:continue
    assert n in (3,5,7) and n+u+v<=7
    # Tangential derivative terms and F-derivative outputs are all ordinary/boundary;
    # track only the lower-degree diagonal return terms and the universal moments.
    if min(k,l)<-1 or min(k,l)>=0:
       A,L=(k+1,0) if k or (k==0 and l==0) else(0,l+1)
       inv=c/(A+L)
       for i,e in enumerate((u,v)):
        if not e:continue
        Z,W=A-(i==0),L-(i==1)
        du,dv=u-(i==0),v-(i==1)
        for J,K,cc in plane.split(Z,W):
         add[J,K,n,du,dv]-=2*cc*e*inv
    else:
       i=int(l==-1)
       inv=c/(2*(1+u+v))
       e=v if not i else -u
       if not e:continue
       p,r=u-i,v-(1-i)
       if p+r==0: lib[(n-1)//2,0,0]+=Fraction(4,n+1)*inv*e
       if p+r==2:
          assert n==3
          lib[1,1,0]+=Fraction(1 if p==1 else 2,3)*inv*e
 return {k:v for k,v in lib.items() if v}
def G6(n):
 return tuple(sorted(tuple(combinations(range(3),2))[:0]+tuple((i,j) for i in range(3) for j in range(3,3+n))))
def at6(G,a,q,perm):
 b=[q-v for v in a]
 arms=[tuple(G.index((i,v)) for i in (perm[2],perm[0],perm[1])) for v in range(3,3+len(G)//3)]
 d,e=[b[G.index(tuple(sorted((perm[2],j))))] if tuple(sorted((perm[2],j))) in G else 0 for j in perm[:2]]
 vt=tuple(tuple(b[i] for i in arm) for arm in arms)
 fac=Fraction(prod(factorial(x-1) for x in b)*factorial(max(DELTA-1,0)),factorial(q-1))
 pp=star.ctx.constant(1)
 sA=sB=sD=0
 for w,u,v in vt:
   val,aa,bb,dd=star.star(q,u,v,w)
   pp*=val
   sA+=aa;sB+=bb;sD+=dd
 r=star.norm(pp*fac,sA+d,sB+e,sD)
 rr=[[int(i)-r.a,int(j)-r.b,-r.d,int(z),int(x),int(y),str(c)] for (i,j,x,y,z),c in r.p.terms()]
 return correction_coeffs(plane.reduce_plane(combine.plane(q,rr)))

exec("def reduce_plane(rows, divided=False):\n    # Every differentiation of a transcendental factor reduces weight by one.\n    levels = [defaultdict(int) for _ in range(21)]\n    def put(i,j,k,l,r,n,p,q,v):\n        if v and 2*n+p+q>=GRADE:\n            level = levels[2*n+p+q]\n            for key,w in divisions(i,j,k,l,r):\n                level[key+(n,p,q)] += v*w\n    for i,j,k,l,r,n,p,q,c in rows:\n        if min(n,p,q)<0 or n+p+q>11:\n            raise ValueError('Expected a product of at most three triangle factors')\n        c=c if isinstance(c,int) else Q(c)\n        if divided:\n            if 2*n+p+q>=GRADE:levels[2*n+p+q][(i,j,k,l,r,n,p,q)]+=c\n        else:put(i,j,k,l,r,n,p,q,c)\n    rational = Q()\n    ordinary, diagonal = defaultdict(int), defaultdict(int)\n    for level in reversed(levels):\n        while level:\n            (i,j,k,l,r,n,p,q),v = level.popitem()\n            if not v:\n                continue\n            if r:\n                assert not (i or j)\n                if r > 1:\n                    c = Q(v)/(r-1)\n                    rational -= c*boundary(0,0,k,l,r-1,n,p,q)\n                    for a,b,m,x,y,w in derivative(n,p,q):\n                        put(a,b,k,l,r-1,m,x,y,c*w)\n                elif not n%2:\n                    # Reflect z and b. (R(b)-R(z))/(2(z-b)) has no diagonal pole.\n                    if k or l:\n                        for key,u in divisions(0,0,k,l,1):\n                            if not key[-1]:\n                                level[key+(n,p,q)] += Q(v*u,2)\n                        for key,u in divisions(k,l,0,0,1):\n                            if not key[-1]:\n                                level[key+(n,p,q)] -= Q(v*u,2)\n                elif n == 1 or k < 0 or l < 0:\n                    diagonal[(k,l,n,p,q)] += v\n                else:\n                    # Only the cubic F term with polynomial coefficient remains.\n                    # Tangential differentiation kills (z-b)^(-1).\n                    h,d = (k+1,0) if l==0 else (0,l+1)\n                    c = Q(v)/(h+d)\n                    rational += c*(boundary(0,0,h,d,1,n,p,q)+boundary(h,d,0,0,1,n,p,q))\n                    for a,b,m,x,y,w in derivative(n,p,q):\n                        put(a,b,h,d,1,m,x,y,-c*w)\n                        put(a+h,b+d,0,0,1,m,x,y,-c*w)\n                continue\n            if -1 in (i,j):\n                if -1 in (k,l):\n                    ordinary[(i,j,k,l,n,p,q)] += v\n                    continue\n                i,j,k,l = k,l,i,j\n                v *= (-1)**n\n            a,b = (i+1,0) if j==0 else (0,j+1)\n            c = Q(v)/(a+b)\n            rational += c*boundary(a,b,k,l,0,n,p,q)\n            for u,t,m,x,y,w in derivative(n,p,q):\n                put(a+u,b+t,k,l,0,m,x,y,-c*w)\n    return rational, {k:v for k,v in ordinary.items() if v}, {k:v for k,v in diagonal.items() if v}\n\n",plane.__dict__)
from sympy import symbols,Poly,expand
from functools import lru_cache
X,Y=symbols('X Y')
I2=X**2-X*Y+Y**2;I3=(X+Y)*(2*X-Y)*(X-2*Y)
refl=[(X,Y),(Y,X),(-X,Y-X),(Y-X,-X),(-Y,X-Y),(X-Y,-Y)]
@lru_cache(None)
def project(p,r):
    d=p+r
    J=[(a,b,expand(I2**a*I3**b)) for a in range(d//2+1) for b in range(d//3+1) if 2*a+3*b==d]
    av=Poly(expand(sum(A**p*B**r for A,B in refl)/6),X,Y)
    if not J:
        assert av.is_zero
        return ()
    from sympy import Matrix
    C=Matrix([[Poly(poly,X,Y).coeff_monomial(X**i*Y**(d-i)) for a,b,poly in J] for i in range(d+1)])
    V=Matrix([av.coeff_monomial(X**i*Y**(d-i)) for i in range(d+1)])
    sol,params=C.gauss_jordan_solve(V)
    assert params.rows==0
    return tuple((a,b,Fraction(str(c))) for (a,b,_),c in zip(J,sol) if c)
assert project(2,1)==((0,1,Fraction(-1,6)),)

def full6(R):
 rat,N,D=R
 lib=Counter(); add=Counter(D); rows=[]
 def prim(A,B,u,v,n,c):
    nonlocal rat
    rat+=c*(boundary.boundary(0,0,A,B,1,n,u,v)+boundary.boundary(A,B,0,0,1,n,u,v))
    rows.append((0,-1,A,B-1,0,n-1,u+1,v,n*c))
    rows.append((-1,0,A-1,B,0,n-1,u,v+1,-n*c))
 while add:
    k,l,n,u,v=max(add,key=lambda x:x[-2]+x[-1])
    c=add.pop((k,l,n,u,v))
    if not c:continue
    assert n in (1,3,5,7,9) and n+u+v<=10,(k,l,n,u,v,c)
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
       p,r=u-i,v-(1-i)
       if min(p,r)<0: continue
       for a,b,d in project(p,r):
          lib[((n-1)//2,a,b)]+=Fraction(4,n+1)*inv*e*d
       if p:rows.append((-1,0,-1,0,0,n+1,p-1,r,-p*inv*e/(n+1)))
       if r:rows.append((0,-1,0,-1,0,n+1,p,r-1,-r*inv*e/(n+1)))
 ar,M,check=plane.reduce_plane(rows)
 assert not check
 C=Counter(N);C.update(M)
 return rat+ar,{k:v for k,v in C.items() if v},{k:v for k,v in lib.items() if v}

from math import comb,lcm
import sys
QFIX,DELTA=5,0; NFIX=2*QFIX-DELTA
GRADE=2*NFIX-3
plane.GRADE=GRADE
from collections import defaultdict
split=plane.split

def centered_monomial(i,j,a):
    # A^i B^j as a polynomial in s=z-b and c=b-a.
    if a==1:i,j=j,i
    h=1 if a else -1
    out=Counter()
    for u in range(i+1):
      for v in range(j+1):
        for r in range(2*j-v+1):
          out[u+v,2*i-u+r]+=comb(i,u)*comb(j,v)*comb(2*j-v,r)*h**(2*j-v-r)
    return {k:c for k,c in out.items() if c}

def shift_variable(H,a,t):
    # Apply 1/[b(b-1)] to H(c)*c^t; emit a centered one-pole decomposition.
    # At a=1 work in x=1-b, where 1/[b(b-1)]=1/[x(x-1)].
    # Rewrite the result back in the c=b-1 convention afterwards.
    U={e+t-1:(c*(-1)**((e+t)%2) if a else c) for e,c in H.items() if c}
    if not U:return ()
    lo,hi=min(U),max(U)
    out=[]
    acc=0
    for e in range(hi,0,-1):
        acc+=U.get(e,0)
        if acc:out.append((e-1,0,acc))
    acc=0
    for e in range(lo,0):
        acc+=U.get(e,0)
        if acc:out.append((e,0,-acc))
    total=sum(U.values())
    if total:out.append((0,-1,total))
    if not a:return out
    # x=−c, x−1=−b
    return [(j,i,c*(-1)**((i+j)%2)) for i,j,c in out]

def decompose_centered(P,a,R):
    # Return rational Laurent pieces of P(s,b-a)/[A B s^R].
    # Here only the summand 1/(z-a) of 1/[z(z-1)] is included.
    byS=defaultdict(dict)
    for (i,j),c in P.items():byS[i][j]=c
    sign=1 if a else -1
    A={}
    for t in range(R):
        A={k:-v for k,v in A.items()}
        for j,v in byS[t].items():A[t+j]=A.get(t+j,0)+v
        for k,l,z in shift_variable(A,a,-t-1):
            yield 0,0,k,l,R-t,sign*z
    C=Counter()
    for (i,j),c in P.items(): C[i+j]+=(-1)**((i-R)%2)*c
    for k,l,z in shift_variable(C,a,-R):
        yield -int(not a),-a,k,l,0,sign*z
    for i,P_i in byS.items():
        for t in range(max(0,i-R)):
            s=i-R-1-t
            for k,l,z in shift_variable(P_i,a,t):
                for u in range(s+1):
                    # s^s=(z-b)^s; a tiny polynomial remainder in the q6 case.
                    for b0,b1,f in split(k+s-u,l):
                        yield u,0,b0,b1,0,sign*z*(-1)**(t+s-u)*comb(s,u)*f


def decompose_no_moving_edges(P,a,R):
    assert a==0
    for (i,j),c in P.items():
        if i<R:
            yield 0,0,j,0,R-i,c
        else:
            d=i-R
            for u in range(d+1):
                yield u,0,j+d-u,0,0,c*(-1)**(d-u)*comb(d,u)

def at6full(G,a,q,perm):
 b=[q-v for v in a]
 arms=[tuple(G.index((i,v)) for i in (perm[2],perm[0],perm[1])) for v in range(3,3+len(G)//3)]
 vt=tuple(tuple(b[i] for i in arm) for arm in arms)
 fac=Fraction(prod(factorial(x-1) for x in b)*factorial(max(DELTA-1,0)),factorial(q-1))
 assert len(set(vt))==1
 w,u,v=vt[0]
 poly,aa,bb,dd=star.star(q,u,v,w)
 assert aa==bb==0
 den=lcm(*(Fraction(str(c)).denominator for k,c in poly.terms()))
 forms=[[Counter() for _ in range(4)] for _ in range(2)]
 for (i,j,x,y,z),c in poly.terms():
    cell=0 if x+y+z==0 else 1 if x else 2 if y else 3
    for a in (0,1):
        for k,h in centered_monomial(i,j,a).items():forms[a][cell][k]+=h*int(Fraction(str(c))*den)
 forms=[[{k:c for k,c in p.items() if c} for p in a] for a in forms]
 def pm(A,B):
    C=defaultdict(int)
    for (a,b),c in A.items():
       for (x,y),d in B.items():
          C[a+x,b+y]+=c*d
    return {k:c for k,c in C.items() if c}

 @lru_cache(None)
 def ps(a,e):
    if not any(e):return {(0,0):1}
    i=max(i for i,x in enumerate(e) if x)
    r=tuple(x-(t==i) for t,x in enumerate(e))
    return pm(ps(a,r),forms[a][i])
 N=len(vt)
 def stream():
    for n in range(N,max(-1,N-4),-1):
       rows=0
       for x in range(N-n+1):
         for y in range(N-n-x+1):
           z=N-n-x-y
           if 2*n+x+y<GRADE:continue
           c=factorial(N)//prod(factorial(k) for k in (z,x,y,n))
           R=n+2*N*dd-2*q+2
           for a in (0,):
              for i,j,k,l,r,t in decompose_no_moving_edges(ps(a,(z,x,y,n)),a,R):
                 if t:yield i,j,k,l,r,n,x,y,c*t
                 rows+=1
       print('Centered grade n',n,'row count',rows,flush=True)
 R=plane.reduce_plane(stream(),True);print('Initial ordinary/diagonal',len(R[1]),len(R[2]),flush=True)
 g=fac*Fraction((-1)**(q-1)*factorial(q-1),factorial(2*q-2)*den**N)
 A=(g*R[0],{k:g*v for k,v in R[1].items()},{k:g*v for k,v in R[2].items()})
 try:
    return full6(A)
 except Exception:
    print('FULL_INITIAL',repr(A),flush=True)
    raise

boundary.boundary=lambda *a:Fraction(0)
plane.boundary=lambda *a:Fraction(0)

G=G6(NFIX);q=QFIX
P=[(1,1,q-1)]*NFIX
edges={(i,j):P[j-3][i] for i,j in G}
assert sum(edges.values())==5*12
for k in range(2,13):
 for J in combinations(range(13),k):
  assert sum(edges.get(e,0) for e in combinations(J,2))<5*(k-1),J
alpha=tuple(q-P[j-3][i] for i,j in G)
r,O,M=at6full(G,alpha,q,(0,1,2))
B=Counter()
for (i,j,k,l,n,u,v),c in O.items():
 opts=[((i,j,k,l,n,u,v),1),((k,l,i,j,n,u,v),(-1)**n),((j,i,l,k,n,v,u),(-1)**n),((l,k,j,i,n,v,u),1)]
 key=min(w for w,e in opts); signs={e for w,e in opts if w==key}
 if len(signs)==1:B[key]+=c*next(iter(signs))
W={w:c for w,c in B.items() if c and 2*w[4]+w[5]+w[6]+1>=GRADE+1}
assert W=={(-1, 0, 0, -1, 7, 1, 2): Fraction(-2363341134788074332049, 13034458683595026825147000), (-1, 0, 0, -1, 8, 0, 1): Fraction(2363341134788074332049, 52137834734380107300588000), (-1, 0, -1, 0, 8, 0, 1): Fraction(-2363341134788074332049, 208551338937520429202352000), (-1, 0, -1, 0, 8, 1, 0): Fraction(-2363341134788074332049, 139034225958346952801568000), (-1, 0, -1, 0, 8, 0, 2): Fraction(2716064967448143898610267, 477817594710971004998219958246), (-1, 0, 0, -1, 9, 0, 0): Fraction(2716064967448143898610267, 4300358352398739044983979624214), (-1, 0, 0, -1, 8, 1, 1): Fraction(-2716064967448143898610267, 477817594710971004998219958246), (-1, 0, -1, 0, 6, 3, 2): Fraction(2363341134788074332049, 14896524209822887800168000), (-1, 0, -1, 0, 6, 1, 4): Fraction(-2363341134788074332049, 14896524209822887800168000)}
print('HIGH',repr(W),flush=True)
assert M=={(3, 1, 0): Fraction(-11978347625285537504973323, 793047487520255795835635628000), (4, 0, 0): Fraction(-2000000000, 28405674184610153277), (3, 0, 0): Fraction(-1569874398925908534782604716722593585667078363157, 1042016273485283528086264828714134457871532480000000)}
print('Filtered diagonal universal table',M,flush=True)

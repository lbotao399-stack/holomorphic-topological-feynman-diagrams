"""(2,0) fan kernels with spoke words at n = 1, 2: three routes.
(a) htk.fan_moments.fan_current_moment (used by n4su2.jet_table through fan_endpoint_moment),
(b) htk.kernel_exact on htk.graph.fan(n) (series-parallel reduction, self-checked against the brute-force layer),
(c) LLC eq-sum-N4 / eq-sum-N4-points: endpoint weights x_1(r,z), x_{n+1}(r,z) integrated exactly (sympy) over the
    LLC domain with the LLC density; normalized moments compared with fan_endpoint_moment."""
import itertools
import random
import sys
import time
from fractions import Fraction as F

import sympy as sp

import htk
from htk.fan_moments import fan_current_moment, fan_endpoint_moment

t0 = time.time()
random.seed(7)
ok_all = True


def report(name, ok, extra=""):
    global ok_all
    ok_all &= bool(ok)
    print("[%s] %s %s" % ("ok" if ok else "FAIL", name, extra), flush=True)


def rq():
    return F(random.randint(-9, 9), random.randint(1, 5))


# (a) vs (b)
for n, maxdeg in ((1, 4), (2, 3)):
    G = htk.fan(n)
    spokes = [2 * i + 1 for i in range(n)] + [2 * n]
    cnt = good = 0
    for trial in range(3):
        lf, ll = (rq(), rq()), (rq(), rq())
        lam = [list(lf)] + [[0, 0] for _ in range(n - 1)] + [list(ll)]
        slots = [(e, i) for e in spokes for i in range(2)]
        for deg in range(maxdeg + 1):
            for word in itertools.combinations_with_replacement(slots, deg):
                powers = {}
                for s in word:
                    powers[s] = powers.get(s, 0) + 1
                a = fan_current_moment(n, lf, ll, powers)
                b = htk.kernel_exact(G, lam, powers=powers)
                cnt += 1
                good += (a == b)
    report("n=%d: fan_current_moment = kernel_exact(fan(%d)) on spoke words, degree <= %d" % (n, n, maxdeg), good == cnt,
           "(%d/%d)" % (good, cnt))

# (c) LLC endpoint weights
r = sp.symbols('r1:7', positive=True)


def llc_weights(n):
    """coefficients of z_j (j = 1..n+1) in x_1(r,z) and x_{n+1}(r,z), LLC eq-sum-N4-points."""
    z = sp.symbols('z1:%d' % (n + 2))
    R = lambda k: r[k - 1]
    x1 = 0
    for j in range(1, n + 1):
        pre = (1 - R(2 * j - 1)) * sp.prod([R(2 * k - 1) for k in range(1, j)])
        inner = sp.prod([(1 - R(2 * k)) for k in range(1, j)]) * z[0]
        for i in range(2, j + 1):
            inner += R(2 * i - 2) * sp.prod([(1 - R(2 * k)) for k in range(i, j)]) * z[i - 1]
        x1 += pre * inner
    x1 += sp.prod([R(2 * k - 1) for k in range(1, n + 1)]) * z[n]
    inner = sp.prod([(1 - R(2 * k)) for k in range(1, n)]) * z[0]
    for i in range(2, n + 1):
        inner += R(2 * i - 2) * sp.prod([(1 - R(2 * k)) for k in range(i, n)]) * z[i - 1]
    xl = R(2 * n) * inner + (1 - R(2 * n)) * z[n]
    x1, xl = sp.expand(x1), sp.expand(xl)
    wf = [x1.coeff(z[j]) for j in range(n + 1)]
    wl = [xl.coeff(z[j]) for j in range(n + 1)]
    dens = sp.prod([R(2 * j - 1) ** (n - j) * R(2 * j) * (1 - R(2 * j)) ** (j - 1) for j in range(1, n)]) * R(2 * n) ** (n - 1)
    return wf, wl, dens


def llc_integrate(expr, n):
    R = lambda k: r[k - 1]
    e = sp.expand(expr)
    e = sp.integrate(e, (R(2 * n - 1), 0, 1 - R(2 * n)))
    e = sp.integrate(e, (R(2 * n), 0, 1))
    for k in range(1, 2 * n - 1):
        e = sp.integrate(e, (R(k), 0, 1))
    return sp.nsimplify(e)


for n, maxdeg in ((1, 4), (2, 3)):
    wf, wl, dens = llc_weights(n)
    norm = llc_integrate(dens, n)
    report("n=%d: LLC density integral = 1/((n!)^3 (n+1))" % n, norm == sp.Rational(1, sp.factorial(n) ** 3 * (n + 1)),
           "(%s)" % norm)
    conserve = sp.simplify(sum(wf) - 1) == 0 and sp.simplify(sum(wl) - 1) == 0
    report("n=%d: sum_j w^f_j = sum_j w^l_j = 1 (translation)" % n, conserve)
    cnt = good = 0
    for deg in range(maxdeg + 1):
        for expo in itertools.product(range(deg + 1), repeat=2 * (n + 1)):
            if sum(expo) != deg:
                continue
            pairs = tuple((expo[2 * j], expo[2 * j + 1]) for j in range(n + 1))
            integrand = dens * sp.prod([wf[j] ** pairs[j][0] * wl[j] ** pairs[j][1] for j in range(n + 1)])
            val = llc_integrate(integrand, n) / norm
            cnt += 1
            good += (F(int(sp.numer(val)), int(sp.denom(val))) == fan_endpoint_moment(pairs))
    report("n=%d: LLC endpoint-weight moments = htk fan_endpoint_moment, total degree <= %d" % (n, maxdeg), good == cnt,
           "(%d/%d)" % (good, cnt))
print("LLC n=2 weights: w^f =", llc_weights(2)[0], " w^l =", llc_weights(2)[1])
print("all checks:", ok_all, " wall %.1f s" % (time.time() - t0))
sys.exit(0 if ok_all else 1)

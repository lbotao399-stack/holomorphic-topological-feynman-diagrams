"""Regular universal Bethe solutions. Floating seeds and independent Acb enclosures."""

from math import pi, prod, sqrt

import numpy as np
from flint import acb, acb_mat, arb, ctx

I = acb(0, 1)


def floating(z, a, b, reduce=False):
    """Exponential tails on ordered differences. Only used in finding seeds."""
    u, v = np.split(z, 2)
    n = len(u)
    d = u[:, None] - v[None, :]
    labels = np.arange(n)
    sign = np.sign(labels[:, None] - labels[None, :])
    g = -4j * sign * np.arctan(np.exp(-sign * d))
    np.fill_diagonal(g, 2j * np.arctan(np.sinh(u - v)))
    f = np.r_[a * u + g.sum(axis=1), b * v - g.sum(axis=0)]
    if reduce:
        f -= 2j * pi * np.round(f.imag / (2 * pi))
    weights = 2j / np.cosh(d)
    jac = np.diag(np.r_[a + weights.sum(axis=1), b + weights.sum(axis=0)])
    jac[:n, n:] = -weights
    jac[n:, :n] = -weights.T
    return f, jac


def improve(z, a, b, reduce=False):
    for _ in range(40):
        f, jac = floating(z, a, b, reduce)
        err = max(abs(f))
        if err < 1e-9:
            return z
        step = np.linalg.solve(jac, f)
        for level in range(14):
            other = z - step * 2.0 ** (-level)
            other = (other - other.reshape(2, -1)[:, ::-1].flatten()) / 2
            if max(abs(floating(other, a, b, reduce)[0])) < err:
                z = other
                break
        else:
            break
    raise ArithmeticError("floating seed failed")


def seed(n, k, h=0, steps=40, rotate=False):
    t = np.arange(n) - (n - 1) / 2
    if not h:
        u = pi * t * (sqrt(2 / (k * n)) + 1j / (2 * n))
        return improve(np.r_[u, u.conj()], k, -k)
    lo, hi = np.full(n, -1.0), np.ones(n)
    for _ in range(53):
        mid = (lo + hi) / 2
        test = (3 * mid - mid**3) * n / 4 < t
        lo, hi = np.where(test, mid, lo), np.where(test, hi, mid)
    z = np.r_[mid, mid] * (pi / 2) * (6 * n / h) ** (1 / 3) + 0j
    center = k + h / 2 if rotate else k
    for p in range(steps + 1):
        d = center * p / steps
        z = improve(z, d + 1j * h / 2, -d + 1j * h / 2)
    if rotate:
        for p in range(1, steps + 1):
            c = (h / 2) * np.exp(1j * (1 - p / steps) * pi / 2)
            z = improve(z, center + c, -center + c, True)
    return z


def operators(z, a, b):
    """Products of rational functions in the holonomies. Sources both -1."""
    n = len(z) // 2
    x = [u.exp() for u in z]
    values = [-(level * u).exp() for level, u in zip([a] * n + [b] * n, z)]
    jac = acb_mat(2 * n, 2 * n)
    for j in range(2 * n):
        jac[j, j] = a if j < n else b
    for j in range(n):
        for l in range(n, 2 * n):
            ratio = ((x[l] + I * x[j]) / (x[l] - I * x[j])) ** 2
            values[j] *= ratio
            values[l] /= ratio
            w = 2 * I / (z[j] - z[l]).cosh()
            jac[j, l] = jac[l, j] = -w
            jac[j, j] += w
            jac[l, l] += w
    assert all(abs(v - 1) < arb(1) / 4 for v in values)
    return acb_mat([[v.log()] for v in values]), jac


def norm(mat):
    return max(sum(t.abs_upper() for t in row).upper() for row in mat.tolist())


def certify(initial, a, b, lifted=False):
    """Newton contraction on complex sup balls, with analytic local log."""
    n = len(initial) // 2
    z = [acb(complex(t)) for t in initial]
    for _ in range(6):
        if lifted:
            z[n:] = [t.conjugate() for t in z[:n]]
        f, jac = operators(z, a, b)
        if norm(f) < arb(2) ** -125:
            break
        delta = jac.solve(f)
        z = [(t - d).mid() for t, d in zip(z, delta.entries())]
    else:
        raise ArithmeticError("Acb refinement failed")

    radius = arb(2) ** -90
    err = arb(0, radius)
    box = [t + acb(err, err) for t in z]
    bound = norm(jac.inv())
    assert bound * norm(f) < radius / 2
    # Sup derivative of a weight on the enlarged difference box.
    dw = arb(0)
    for u in box[:n]:
        for v in box[n:]:
            d = u - v
            assert abs(d.cosh()) > 0
            dw = max(dw, (2 * d.sinh() / d.cosh() ** 2).abs_upper())
    assert 4 * n * radius * dw * bound < arb(1) / 2
    for node in (box[:n], box[n:]):
        for j, u in enumerate(node):
            assert all(abs(((u - v) / 2).sinh()) > 0 for v in node[:j])
    if lifted:
        # The actual root is conjugate by reflection of the system.
        # Use a symmetric centre in the certification below.
        assert a == -b.conjugate()
        assert all(z[j] == z[n + j].conjugate() for j in range(n))
        assert all(abs(u.imag) < arb.pi() / 4 for u in box)
        assert all(box[j].real < box[j + 1].real for j in range(n - 1))
        for j, u in enumerate(box[:n]):
            rhs = arb.pi() * (2 * j - n + 1)
            lhs = (-I * a * u).real + sum(
                2 * ((u - v).real.sinh() / (u - v).imag.cos()).atan() for v in box[n:]
            )
            assert abs(lhs - rhs) < arb.pi()
    result, mat = operators(box, a, b)
    assert all(f.contains(0) for f in result.entries())
    return box, mat.det()


def weight(box, det, check=False):
    n = len(box) // 2
    u, v = box[:n], box[n:]
    cross = prod(abs(2 * (p - q).cosh()) for p in u for q in v)
    vectors = prod(
        abs(2 * ((p - q) / 2).sinh()) ** 2
        for node in (u, v)
        for j, p in enumerate(node)
        for q in node[:j]
    )
    value = abs(det) * cross / vectors
    assert value > 0
    if check:
        # Direct ordered products, including signs and all square roots.
        x, y = ([w.exp() for w in node] for node in (u, v))
        vector = prod(
            1 - p / q
            for node in (x, y)
            for j, p in enumerate(node)
            for l, q in enumerate(node)
            if j != l
        )
        a = prod(I * p * q / (q - I * p) ** 2 for p in x for q in y)
        b = prod(I * p * q / (q + I * p) ** 2 for p in x for q in y)
        assert abs((det / vector) ** 2 / (a * b)).overlaps(value**2)
    return value.log()


def tight(value, scale=10**8):
    i = int((scale * value).lower().floor().unique_fmpz())
    assert i < scale * value < i + 1
    return i


def gravity(n, k, h, shifted):
    d = arb(k) ** 2
    c = arb(k) ** 3 + 3 * h**2 * n
    if shifted:
        d += k * h + arb(h) ** 2 / 6
        c += arb(h * k * (3 * k + h)) / 2
    assert c > 0 and c**2 > d**3
    y = d.sqrt() * ((c / (d * d.sqrt())).acosh() / 3).cosh()
    assert (4 * y**3 - 3 * d * y - c).contains(0)
    return (
        arb(3).sqrt() * arb.pi() * (y**2 - d).sqrt() ** 3 * (4 * y**2 + d) / (10 * h**3)
    )


def gas(n, k, h):
    # Positive endpoint in units of pi. Exact dyadic trials.
    lo, hi = arb(0), arb(6 * n)
    for _ in range(110):
        mid = (lo + hi) / 2
        value = 3 * k * mid**2 + h * mid**3
        if value == 6 * n:
            lo = hi = mid
            break
        if value < 6 * n:
            lo = mid
        else:
            assert value > 6 * n
            hi = mid
    t = lo.union(hi)
    mu = k * t / 2 + h * t**2 / 4
    return arb.pi() * (
        mu * n - (mu**2 * t - (2 * h * mu + k**2) * t**3 / 12 + h**2 * t**5 / 80) / 2
    )


def crossover():
    print("N k h. Floors of 10^8 times handle log / respective leading actions.")
    print("Imaginary sum (sphere gas), real sum (unshifted, shifted Page).")
    for n, k, h in (
        (5, 1, 1),
        (9, 3, 5),
        (50, 1, 1),
        (72, 6, 5),
        (100, 2, 1),
        (128, 2, 1),
    ):
        center = k + arb(h) / 2
        z = seed(n, k + h / 2, h)
        box, det = certify(z, acb(center, arb(h) / 2), acb(-center, arb(h) / 2), True)
        positive = weight(box, det, n <= 9)
        trial = seed(n, k, h, rotate=True)
        box, det = certify(trial, acb(k + h), acb(-k))
        physical = weight(box, det, n <= 9)
        print(
            n,
            k,
            h,
            tight(positive / gas(n, center, h)),
            *(tight(physical / gravity(n, k, h, s)) for s in (False, True)),
            flush=True,
        )


def main():
    ctx.prec = 192
    print("Physical ABJM. Floor of 10^8 log|H| / (pi sqrt(2 k) N^(3/2)/3).")
    for k in (1, 2):
        for n in (1, 2, 8, 16, 32, 64, 128):
            z = seed(n, k)
            box, det = certify(z, acb(k), acb(-k), True)
            assert (-1) ** n * det.real > 0 and det.imag.contains(0)
            value = weight(box, det, n <= 16)
            leading = arb.pi() * (2 * k * arb(n) ** 3).sqrt() / 3
            print("k", k, "N", n, tight(value / leading), flush=True)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Replay requires Python assertions")
    main()
    crossover()

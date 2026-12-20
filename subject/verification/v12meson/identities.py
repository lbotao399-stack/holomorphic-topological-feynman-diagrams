"""Polynomial checks of the two-factor primitive before substituting any letters."""

from operators import Poly


def wave(name):
    return tuple(Poly({((name + str(j),), 0): 1}) for j in (1, 2))


def pair(u, v):
    return u[0] * v[1] - u[1] * v[0]


def add(*args):
    return tuple(sum(axis) for axis in zip(*args, strict=True))


def scaled(n, u):
    return tuple(n * x for x in u)


def coeff(x, k, y):
    # Twelve times f.
    return pair(k, add(x, scaled(4, y))) * pair(add(k, scaled(2, y)), x)


def averaged(x, k, u, v):
    # 36 times the integral of f(x;k,r*u+s*v) over the unit square.
    n = pair(k, x)
    ku, kv = pair(k, u), pair(k, v)
    xu, xv = pair(x, u), pair(x, v)
    return (
        3 * n * n
        + 6 * n * (ku + kv)
        - 3 * n * (xu + xv)
        - 8 * (ku * xu + kv * xv)
        - 6 * (ku * xv + kv * xu)
    )


def replay():
    x, y, k, t, u = map(wave, "xyktu")
    shift = scaled(2, add(x, y))
    raw = 2 * pair(k, add(t, shift)) * pair(t, add(k, shift)) - 12 * pair(k, x) * pair(
        t, y
    )
    direct = (
        coeff(x, t, y)
        - coeff(add(x, k), t, y)
        + coeff(y, k, x)
        - coeff(add(y, t), k, x)
    )
    assert raw == direct and raw
    print("two ghost species, polynomial terms", len(raw))
    alt = (
        coeff(x, k, add(y, t))
        - coeff(x, k, y)
        - coeff(x, t, add(y, k))
        + coeff(x, t, y)
    )
    assert alt == -12 * pair(k, t) * pair(x, add(scaled(2, y), k, t)) and alt
    print("two ghosts of one species, polynomial terms", len(alt))
    cyc = [
        pair(b, c) * averaged(x, a, b, c)
        for a, b, c in ((k, t, u), (t, u, k), (u, k, t))
    ]
    assert all(cyc) and not sum(cyc)
    print(
        "three ghosts of one species, terms before cyclic sum",
        *[len(p) for p in cyc],
        "after",
        len(sum(cyc)),
    )


if __name__ == "__main__":
    replay()

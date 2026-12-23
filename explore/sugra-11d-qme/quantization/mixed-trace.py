"""Independent scalar test of the two-root trace by polarized jet coefficients."""

from functools import cache
from math import comb, factorial


def falling(n, k):
    return factorial(k) * comb(n, k)


def letters(w):
    return tuple(
        (j, m + 1 - 3 * j) for m in range(1, w + 1) for j in range((m + 1) // 3 + 1)
    )


@cache
def words(w, start=0):
    if w == 0:
        return ((),)
    result = []
    for i, (j, k) in enumerate(letters(w)[start:], start):
        for tail in words(w - (3 * j + k - 1), i):
            result.append(((j, k),) + tail)
    return tuple(result)


def pole(word, offset):
    return offset + sum(1 - j for j, _ in word)


def laurent(w, offset):
    total = sum(pole(word, offset) <= 1 for word in words(w))
    for p in range(2, w + 2):
        total += sum(pole(word, offset) == p for word in words(w + 1 - p))
    return total


def product(a, b, d):
    out = {}
    for (i, exps), x in a.items():
        for (j, powers), y in b.items():
            if i + j >= d:
                continue
            key = (i + j, tuple(sorted(exps + powers)))
            out[key] = out.get(key, 0) + x * y
    return {key: value for key, value in out.items() if value}


@cache
def jet(j, k, d):
    if j:
        return {
            (4 * j + l - 2, ((j, l),)): falling(l, k) for l in range(k, d - 4 * j + 2)
        }
    return {
        (l, ((0, l),) if l else ()): falling(l + 2, k) - falling(l, k)
        for l in range(k - 2, d)
    }


@cache
def unit(power, d):
    # g(0) is set to one. The constant 2 per B letter only rescales columns.
    assert power >= 2
    if power == 2:
        return {(0, ()): 1}
    h = {(l, ((0, l),)): 1 for l in range(1, d)}
    a = {(0, ()): 1}
    out = dict(a)
    for i in range(1, d):
        a = product(a, h, d)
        v = (-1) ** i * comb(power - 3 + i, i)
        out.update({key: v * n for key, n in a.items()})
    return out


def trace(word, offset, d):
    m = pole(word, offset)
    if m <= 1:
        return {}
    # Multiply every column by the same even unit g(z)^2 g(-z)^2.
    a = unit(m, d)
    for j, k in reversed(word):
        a = product(a, jet(j, k, d), d)
        if not a:
            break
    b = {(l, ((0, l),) if l else ()): (-1) ** l for l in range(d)}
    for _ in range(2):
        a = product(a, b, d)
    return {key: n for key, n in a.items() if (d - key[0]) % 2 == 0}


def rank(w, offset, prime=1009):
    d = w + offset
    basis = {}
    for word in words(w):
        column = {
            key: n % prime for key, n in trace(word, offset, d).items() if n % prime
        }
        while column:
            key = max(column)
            if key not in basis:
                a = pow(column[key], -1, prime)
                basis[key] = {k: a * n % prime for k, n in column.items()}
                break
            a = column[key]
            for k, n in basis[key].items():
                b = (column.get(k, 0) - a * n) % prime
                if b:
                    column[k] = b
                else:
                    column.pop(k, None)
    return len(basis)


if __name__ == "__main__":
    print("weight offset tangent trace-rank normalized")
    for w in range(11):
        for offset in (-1, 0, 1, 2, 3):
            r = rank(w, offset)
            expected = laurent(w, offset)
            print(w, offset, len(words(w)), r, expected)
            assert r + expected == len(words(w))

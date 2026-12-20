"""Exterior-polynomial verification of the LLC functional derivative and product signs."""

from itertools import product


def add(*terms):
    result = {}
    for term in terms:
        for word, value in term.items():
            result[word] = result.get(word, 0) + value
    return {word: v for word, v in result.items() if v}


def times(*terms):
    result = {(): 1}
    for term in terms:
        if isinstance(term, int):
            term = {(): term}
        out = {}
        for left, a in result.items():
            for right, b in term.items():
                if set(left).isdisjoint(right):
                    sign = (-1) ** sum(i > j for i in left for j in right)
                    word = tuple(sorted(left + right))
                    out[word] = out.get(word, 0) + sign * a * b
        result = {word: v for word, v in out.items() if v}
    return result


def wedge(*ids):
    return times(*({(index,): 1} for index in ids))


def diff(index, poly):
    out = {}
    for w, value in poly.items():
        if index in w:
            pos = w.index(index)
            out[w[:pos] + w[pos + 1 :]] = (-1) ** pos * value
    return out


def integral(triple, poly):
    for index in triple:
        poly = diff(index, poly)
    return poly


def delta(first, second):
    return times(*(add(wedge(i), times(-1, wedge(j))) for i, j in zip(first, second)))


def gamma(eta, i):
    return times(-1, wedge(eta[(i + 1) % 3], eta[(i + 2) % 3]))


def beta(eta, ids, poly):
    return add(
        *(
            times(-1, wedge(index), diff(letter, poly))
            for index, letter in zip(eta, ids)
        )
    )


def check_delta():
    eta = (0, 1, 2)
    a = (3, 4, 5)
    b = (6, 7, 8)
    # (A.13), (A.16). The factors ig cancel in the c and b channels.
    letters = (9, 10, 11)
    target = delta(eta, a)
    terms = [wedge(*eta), times(-1, wedge(*a))]
    for i in range(3):
        terms.append(times(gamma(eta, i), wedge(a[i])))
        terms.append(
            beta(
                eta,
                letters,
                times(-1, wedge(a[(i + 1) % 3], a[(i + 2) % 3], letters[i])),
            )
        )
    assert add(*terms) == target
    # (A.17), including the leading minus of the propagator.
    assert integral(eta, times(-1, delta(eta, a), delta(eta, b))) == times(
        -1, delta(a, b)
    )
    assert integral(eta, times(-1, wedge(*eta), -1)) == {(): 1}
    for i, j in product(range(3), repeat=2):
        out = integral(eta, times(-1, gamma(eta, i), -1, wedge(eta[j])))
        assert out == ({(): -1} if i == j else {})
        contraction = integral(
            eta, times(diff(a[i], delta(eta, a)), diff(b[j], delta(eta, b)))
        )
        if i == j:
            assert not contraction
        else:
            k = 3 - i - j
            sign = 1 if j == (i + 1) % 3 else -1
            assert contraction == times(sign, add(wedge(b[k]), times(-1, wedge(a[k]))))
    print(
        "LLC delta 8 coefficients, propagator, b-c and 9 scalar-fermion channels passed"
    )
    print("9 ordered polarizations give the oriented odd difference or zero")


def check_product():
    eta = (0, 1, 2)
    xi = (3, 4, 5)
    fermion = (6, 7, 8)
    c1, c2, old = 9, 10, 11
    # First base derivative. Suppress the common nonzero trace multiplicity.
    first = integral(
        eta, times(wedge(c1), beta(eta, fermion, wedge(fermion[1])), gamma(eta, 1))
    )
    assert first == times(-1, wedge(c1))
    # Test the quadratic mediator by first extracting it from dC.
    a = (12, 13, 14)
    part = add(wedge(a[1], fermion[0]), times(-1, wedge(a[0], fermion[1])))
    component = diff(a[1], diff(a[0], times(part, part)))
    assert component == times(-2, wedge(*fermion[:2]))
    pair = beta(eta, fermion, beta(xi, fermion, component))
    assert pair == times(-2, add(wedge(eta[0], xi[1]), times(-1, wedge(eta[1], xi[0]))))
    got = []
    for i, j in product(range(2), repeat=2):
        # The old product is odd. Both superfield derivatives are even.
        term = times(wedge(c1, c2), gamma(eta, i), gamma(xi, j), wedge(old), pair)
        out = integral(eta, integral(xi, term))
        expected = 2 * (j - i)
        assert out == times(expected, wedge(c1, c2, old))
        assert integral(xi, integral(eta, term)) == times(-1, out)
        got.append(expected)
    print("one-loop odd sign -1, two-loop ordered signs before tr(t_A t_B):", got)
    print("interchanging integration order alone reverses the two nonzero signs")


if __name__ == "__main__":
    check_delta()
    check_product()

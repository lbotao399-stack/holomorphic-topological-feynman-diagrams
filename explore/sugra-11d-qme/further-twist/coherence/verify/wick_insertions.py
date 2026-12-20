"""Odd translation insertion against one complete two-endpoint Wick kernel."""

from collections import Counter
from itertools import product


def add(*polys):
    terms = Counter()
    for p in polys:
        terms.update(p)
    return {m: c for m, c in terms.items() if c}


# Canonical order of the odd letters μ₀, β₀, μ₁, β₁, then ν₀, γ₀, ν₁, γ₁ even.
# Subscripts here are edge endpoints. Retain the single coordinate on which
# the insertion acts. Other vector coordinates supercommute independently.
def derivative(poly, i):
    out = {}
    for w, c in poly.items():
        if not w[i]:
            continue
        sign = (-1) ** sum(w[:i]) if i < 4 else 1
        out[w[:i] + (w[i] - 1,) + w[i + 1 :]] = sign * c * w[i]
    return out


def negative_even_multiple(poly, i):
    return {w[:i] + (w[i] + 1,) + w[i + 1 :]: -c for w, c in poly.items()}


def insertion(poly, *, affine=True):
    terms = []
    for i in (0, 2):
        if affine:
            terms.append(derivative(poly, i))
        terms.append(negative_even_multiple(derivative(poly, i), 4 + i))
        terms.append(negative_even_multiple(derivative(poly, i + 1), 5 + i))
    return add(*terms)


def wick(poly, orientations):
    terms = []
    for i in orientations:
        j = 2 - i
        # The odd derivative at one end pairs with an even one at the other.
        terms.append(derivative(derivative(poly, i), 5 + j))
        terms.append(derivative(derivative(poly, i + 1), 4 + j))
    return add(*terms)


def check(*, affine):
    checked = failed_control = 0
    for w in product(*([range(2)] * 4 + [range(3)] * 4)):
        poly = {w: 1}
        for orientations in ((0,), (0, 2)):
            result = add(
                insertion(wick(poly, orientations), affine=affine),
                wick(insertion(poly, affine=affine), orientations),
            )
            if len(orientations) == 2:
                assert not result, (w, result)
                checked += 1
            else:
                failed_control += int(bool(result))
    assert checked == 1296 and failed_control == 567
    print(
        "affine" if affine else "linear",
        "full Wick checks",
        checked,
        "failed single-orientation controls",
        failed_control,
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with Python assertions enabled.")
    check(affine=True)
    check(affine=False)

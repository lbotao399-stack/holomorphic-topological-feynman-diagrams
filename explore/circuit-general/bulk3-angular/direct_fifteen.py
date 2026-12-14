"""Independent exceptional fields and weighted first rows on fifteen graphs."""

from direct_means import indices, table
from one_square import g, chart
import json


def run():
    extra = (130, 135, 146, 148, 182)
    discriminants = []
    for j in indices + extra:
        _, _, f, _, _ = chart(j, discriminants)
        assert f.degree() == 10
    return dict(
        indices=indices + extra,
        extra=[table(i) for i in extra],
        primes=g.products(discriminants),
    )


if __name__ == "__main__":
    print(json.dumps(run(), indent=1))

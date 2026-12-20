"""The central extension tests at weights zero and sixteen."""

import check_ham
import check_relative


def check_zero():
    groups = {}
    for word in check_ham.words(0):
        basis = groups.setdefault(len(word), {})
        basis[word] = len(basis)
    n = max(groups)
    for prime in (251, 1009):
        b = [
            check_ham.rank(groups.get(k - 1, {}), groups.get(k, {}), prime)
            for k in range(n + 2)
        ]
        h = [len(groups.get(k, {})) - b[k] - b[k + 1] for k in range(n + 1)]
        print("weight 0", prime, "ranks", b, "homology", h)
        assert h == [1, 0, 0, 0, 0, 0, 0, 1]


if __name__ == "__main__":
    check_zero()
    for prime in (251, 1009):
        print("prime", prime)
        check_relative.chain(16, prime, minimum=6)

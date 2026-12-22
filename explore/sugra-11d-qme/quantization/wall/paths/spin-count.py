"""Enumeration for the Clifford filtration. No dimension estimation by sampling."""


def symbols(total, *, high_f, no_singles):
    # The two spinors account for two of the total arguments.
    for h in range(total - 1):
        q = total - h - 2
        for x in range(1 if no_singles else 6):
            for b in range(11):
                for c in range(2):
                    m = x + b + c
                    for r in range(q // 4 + 1):
                        left = q - x - 3 * b - 5 * c - 4 * r
                        if left < 0 or left % 2:
                            continue
                        s = left // 2
                        for order in range(max(m - 6, 0) if high_f else 1):
                            if not (m - order) % 2:
                                continue
                            if 2 * (s + r) + m + order < 13:
                                continue
                            strips = s + r + h + bool(order)
                            width = bool(x) + b + c + s + r + h
                            if strips < 5 and width < 8 + h:
                                continue
                            yield h, m, order, x, b, c, s, r


print("h m order singles triples quintuples two-forms four-forms")
for total, high_f in [(21, True), (20, False)]:
    print("total", total, "high f" if high_f else "no singles")
    answers = sorted(symbols(total, high_f=high_f, no_singles=not high_f))
    for row in answers:
        print(*row)
    if high_f:
        assert answers == [(2, 7, 0, 5, 2, 0, 3, 0)]
    else:
        assert answers == [
            (1, 1, 0, 0, 0, 1, 6, 0),
            (1, 1, 0, 0, 1, 0, 5, 1),
            (1, 1, 0, 0, 1, 0, 7, 0),
            (3, 1, 0, 0, 1, 0, 6, 0),
        ]

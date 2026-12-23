"""Integer checks of the simultaneous strict cutoff, density degrees and coupling."""


def replay():
    profiles = 0
    contacts = 0
    for cutoff in range(4, 101):
        for k in range(4, cutoff + 1):
            b, a = divmod(k, 3)
            p = 2 * k - 3
            assert 2 * k + 3 >= 8 and 2 * k - 1 >= 2
            assert (2 * k + 4) + 5 == p + 12 and 10 * k - 15 == 5 * p
            omitted = []
            for w in range(1, 2 * k + 4, 2):
                h = 2 * k + 3 - w
                n = k + (w - 1) // 2
                deriv = 7 * k + (w + 1) // 2
                power = b + (w - 1) // 2
                assert 5 * n + h - w == deriv
                assert 2 * deriv - 2 * h - 3 * w == 10 * k - 5
                assert power >= 0
                if h:
                    assert power + 1 == b + (w + 1) // 2
                    assert deriv + 2 == 7 * k + (w + 3) // 2 + 1
                if n > 2 * cutoff - 1:
                    omitted.append((w, h + 6))
                profiles += 1
            assert omitted == ([(2 * k + 1, 8), (2 * k + 3, 6)] if k == cutoff else [])
            assert 2 * k + 1 == p + 4 <= p + 6
        k = cutoff
        b, a = divmod(k, 3)
        for r in range(k // 3 + 1):
            vertices, edges = 10 * r + 2, 12 * r + 1
            if r:
                assert 2 * edges > 2 * vertices
                assert 5 * (edges - 1) == 6 * (vertices - 2)
            assert 3 * vertices + 2 * (k - 3 * r) - 2 * edges == 2 * k + 4
            assert -5 * vertices + 10 * (k - 3 * r) + 5 * edges + 20 * r == 10 * k - 5
            for triples in range(b - r + 1):
                if a + 3 * triples > 2 * vertices:
                    continue
                source_u = b - r - triples
                for w in range(1, 2 * k + 4, 2):
                    total_forms = w + edges
                    assert (total_forms - vertices) % 2 == 0
                    assert (
                        source_u + (total_forms - vertices) // 2 + triples
                        == b + (w - 1) // 2
                    )
                    contacts += 1
    print("cutoffs 4 to 100, input profiles", profiles, "contact totals", contacts)
    print(
        "sixth order   w   vectors  derivatives  g power   n   ordinary residual vectors"
    )
    for w in range(1, 16, 2):
        print(
            6, w, 15 - w, 42 + (w + 1) // 2, 2 + (w - 1) // 2, 6 + (w - 1) // 2, 21 - w
        )


if __name__ == "__main__":
    replay()

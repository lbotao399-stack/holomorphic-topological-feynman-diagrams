"""Low-degree sheaf terms of the lowering complex with one and two auxiliary forms."""

from contextlib import redirect_stdout
from io import StringIO
from pathlib import Path
from runpy import run_path

with redirect_stdout(StringIO()):
    lowering = run_path(str(Path(__file__).with_name("lowering.py")))
degree = lowering["degree"]
shapes = lowering["shapes"]


def check(m, q, s, verbose=False):
    kernels = []
    first = []
    section = []
    for r in range(q - 2):
        u = q - 3 - r
        for torsion in range(min(1, r) + 1):
            a = 2 - torsion
            w = m - torsion
            t = s + 5 - q + 2 * (r - torsion)
            for b in range(r - torsion + 1):
                for d in range(u + 1):
                    seen = [x for x in shapes(w - d) if degree(x, a, t, b) == u - d]
                    if not seen:
                        continue
                    if d > 0:
                        raise ValueError((m, q, s, r, a, t, b, d, seen))
                    if not u:
                        assert w > 2 * t + b * (3 - a)
                        section.append((w, t, b))
                    elif u == a:
                        assert not b
                        kernels.append((a, w, t, len(seen)))
                        for x in seen:
                            lead, i, j = x
                            assert lead - i >= a + 3
                            mu = (lead - 1, i, j)
                            assert degree(mu, a, t, 1) != a - 1
                    else:
                        assert (m, q, s, r, a, t, b) == (16, 5, 2, 1, 2, 4, 1)
                        assert seen == [(6, 5, 5)]
                        first.append(seen[0])
                        assert degree((6, 5, 4), 2, 4, 2) != 0
                        assert seen[0][0] > t
            if u >= 2:
                assert all(degree(x, 1, t) != 0 for x in shapes(w - 1))
    if verbose:
        print(
            "slots, vectors, twist",
            m,
            q,
            s,
            "contractions",
            kernels,
            "extra first row",
            first,
            "conic tests",
            section,
        )


for m, qmax, s in ((14, 3, 0), (15, 4, 1), (16, 5, 2), (17, 5, 1), (18, 5, 0)):
    for q in range(qmax + 1):
        for r in range(s + 1):
            check(m, q, r, q == qmax and s == r)
for m in range(14, 19):
    print("depth", m, "full", 5 * (m - 1) - 3 * m, "positive", m - 5)

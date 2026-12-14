"""Independent position integration and determinant-line test at all core ranks."""

from collections import defaultdict
from hashlib import sha256
from pathlib import Path
import json
import subprocess
import sys
from tempfile import TemporaryDirectory

from flint import fmpz_mat

here = Path(__file__).resolve().parent
base = here.parents[1] / "explore/five-d-cs-costello/order-six"
sys.path.insert(0, str(base / "cartan"))
import core

p = core.P


def cotree(E, T):
    L = [[0] * 10 for j in range(10)]
    d = 1
    for (i, j), x in zip(E, T):
        d = d * x % p
        y = pow(x, -1, p)
        L[i][j] -= y
        L[j][i] -= y
        L[i][i] += y
        L[j][j] += y
    return d * int(fmpz_mat([r[1:] for r in L[1:]]).det()) % p


def compile_engine(data):
    source = (base / "color-spans/values.cpp").read_text().split("int main()")[0]
    source = source.replace("F density(", "F velocity[12];\nF density(").replace(
        "F factor=scale;",
        "for(int i=0;i<12;++i)hol[i][0]=velocity[i];\nF factor=scale;",
    )
    main = (base / "cartan/core_main.cpp").read_text()
    a = main.index("totals[k]=1+")
    b = main.index("if(mark[k])", a)
    main = main[:a] + "totals[k]=k==0 ? pt : (k<=2 ? 1 : k+1);\n" + main[b:]
    assert main.count("pt<=3") == 1
    main = main.replace("pt<=3", "pt<=8")
    with TemporaryDirectory() as temp:
        cpp = Path(temp) / "pole.cpp"
        exe = Path(temp) / "pole"
        cpp.write_text(source + main)
        subprocess.run(
            ["c++", "-O3", "-march=native", "-std=c++17", str(cpp), "-o", str(exe)],
            check=True,
        )
        return subprocess.check_output([exe], input=data.encode())


def main(path):
    stream = Path(path).read_bytes()
    assert (
        sha256(stream).hexdigest()
        == json.loads((base / "cartan/star.json").read_text())["outputs_sha256"]
    )
    cores = json.loads((base / "census/receipt_10.json").read_text())["census"][
        "core_rows"
    ]
    points, _ = core.nodes()
    rows = [str(len(points))]
    for point in points:
        rows.append(
            " ".join(str(x.numerator * pow(x.denominator, -1, p) % p) for x in point)
        )
    for line in stream.splitlines():
        item = json.loads(line)
        if isinstance(item, dict):
            continue
        j, g, m, D, W = item
        E = cores[g]["edges"]
        expanded = []
        for i, (a, b) in enumerate(E):
            if m[i]:
                l = 10 + sum(m[:i])
                expanded.extend([(a, l), (l, b)])
            else:
                expanded.append((a, b))
        _, C, f = core.soft.frame(expanded)
        rows.append(" ".join(map(str, [g, j, D, *m] + sum(C + f + W, []))))
    assert len(rows) == 1 + len(points) + 598
    raw = compile_engine("\n".join(rows) + "\n")
    sums = defaultdict(lambda: [0] * 24)
    for line in raw.splitlines():
        g, j, *r = map(int, line.split())
        assert len(r) == 24
        sums[g] = [(x + y) % p for x, y in zip(sums[g], r)]
    out = {}
    for g, v in sorted(sums.items()):
        E = cores[g]["edges"]
        det = [cotree(E, [x, 1, 1, *range(4, 16)]) for x in range(1, 9)]
        slope = det[1] - det[0]
        assert all(
            (t - det[0] - slope * i) % p == 0 and t != 0 for i, t in enumerate(det)
        )
        root = (1 - det[0] * pow(slope, -1, p)) % p
        values = []
        for d in range(3):
            z = [t**7 * v[3 * i + d] % p for i, t in enumerate(det)]
            val = 0
            c = 1
            for i in range(7):
                val = (val + c * z[0]) % p
                c = c * (root - 1 - i) * pow(i + 1, -1, p) % p
                z = [(y - x) % p for x, y in zip(z, z[1:])]
            assert z == [0]
            values.append(val)
        out[str(g)] = dict(root=root, at_root=values)
    return dict(
        nodes=len(points),
        placements=len(raw.splitlines()),
        cores=out,
        digest=sha256(raw).hexdigest(),
    )


if __name__ == "__main__":
    print(json.dumps(main(sys.argv[1]), indent=2))

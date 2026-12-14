"""Exact prefix moments of the original twistor determinant, including all series-chain fractions."""

from fractions import Fraction
from pathlib import Path
from hashlib import sha256
from math import prod
import json, gzip, sys
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import complete
import geometric_interpolation as gi
from product_cubature import compressed_rule
import joint_denominator as jd
from fast_sample import VectorSampler
from core_sample import SingularSampleError


class First(VectorSampler):
    def __init__(self, reduction, threads):
        super().__init__(reduction, threads=threads)
        assert (
            reduction.n == 5
            and reduction.H == 3
            and len(self.interiors) == 6
            and len(reduction.chains) == 10
        )
        self.compressed_cubature = compressed_rule(self.dimensions, 10)
        self.node_count = (
            len(self.compressed_cubature["nodes"])
            if self.compressed_cubature
            else self.tensor_node_count
        )
        self.fraction_moments = True
        self.base = VectorSampler(reduction, threads=threads)
        self.base.compressed_cubature = self.compressed_cubature
        self.base.node_count = self.node_count

    def accepts_prime(self, p):
        return self.base.accepts_prime(p)

    def _data(self, p):
        return self.base._data(p)


def blocks(g, p, s):
    k = gi.interpolation_kernel(p, g.codes, len(g.edge_order), g.base)
    pts = np.ascontiguousarray(k["points"][:, np.argsort(g.edge_order)])
    cols = s.samples(pts, p)
    t = k["tree"]
    size = len(g.codes)
    v = []
    for col in cols.T:
        pol = t.context(list(map(int, col)))
        num = t.product.reverse(degree=size).mul_low(pol, size).reverse(degree=size - 1)
        vals = np.array(
            [int(x) * z % p for x, z in zip(t.evaluate(num), k["inverse_derivative"])],
            dtype=np.int64,
        )
        v.append(vals)
    point = np.array(
        [2 + ((j + 1) ** 2 + 7) % 19 for j in range(len(g.edge_order))], dtype=np.int64
    )
    actual = s.samples(point[None, :], p)[0]
    factors = np.ones(len(g.codes), dtype=np.int64)
    for e, u in enumerate(point):
        factor = np.array([pow(int(u), a, p) for a in range(g.base)], dtype=np.int64)
        factors = (factors * factor[g.exponents[g.indices, e]]) % p
    for v0, x in zip(v, actual):
        assert int((v0 * factors % p).sum()) % p == x
    return np.array(v).T


def setup(r, g, s):
    cert = jd.coefficient_certificate(r)
    assert int(cert["source_scaling_factor"]) == 1
    moment = jd.moment_certificate(s.dimensions, 10, 5)
    D = moment["joint_moment_denominator"]
    d0 = cert["denominator"]
    assert D % d0 == 0
    H = int(cert["coefficient_bound"]) * (D // d0)
    return dict(
        denominator=D,
        bound=str(H),
        total_degree=10,
        degree_per_block=5,
        base_denominator=d0,
        denominator_sha256=moment["complete_moment_sha256"],
        nodes=s.node_count,
        axes=s.dimensions,
        input=complete._fingerprint(r, g.plan),
        codes_sha256=sha256(np.array(g.codes, dtype=np.int64).tobytes()).hexdigest(),
        support=len(g.codes),
    )


def reconstruct(index, r, g, s, folder):
    header = setup(r, g, s)
    D, H = header["denominator"], int(header["bound"])
    mod = 1
    acc = None
    primes = []
    case = folder / str(index)
    case.mkdir(parents=True, exist_ok=True)
    output = case / "all.txt.gz"
    fingerprint = sha256(json.dumps(header, sort_keys=True).encode()).hexdigest()
    for p in complete.primes_for(r):
        path = case / f"{fingerprint}-{p}.npy"
        if path.exists() and path.with_suffix(".sha256").exists():
            assert (
                sha256(path.read_bytes()).hexdigest()
                == path.with_suffix(".sha256").read_text()
            )
            v = np.load(path, allow_pickle=False)
            assert (
                v.shape == (len(g.codes), 7)
                and v.dtype == np.int64
                and (0 <= v).all()
                and (v < p).all()
            )
        else:
            try:
                v = blocks(g, p, s)
            except SingularSampleError:
                continue
            tmp = path.with_suffix(".tmp.npy")
            np.save(tmp, v, allow_pickle=False)
            tmp.replace(path)
            path.with_suffix(".sha256").write_text(
                sha256(path.read_bytes()).hexdigest()
            )
        res = (v * (D % p) % p).astype(object)
        if acc is None:
            acc = res
        else:
            acc += ((res - acc) * pow(mod, -1, p) % p) * mod
        mod *= p
        primes.append(p)
        print(
            f"case {index} prime {p} modulus {mod.bit_length()} bits, need {(2*H).bit_length()}",
            file=sys.stderr,
            flush=True,
        )
        if mod > 2 * H:
            acc[acc > mod // 2] -= mod
            assert np.max(np.abs(acc)) <= H
            payload = "".join(" ".join(map(str, row)) + "\n" for row in acc).encode()
            tmp = output.with_suffix(".tmp")
            tmp.write_bytes(gzip.compress(payload, mtime=0))
            tmp.replace(output)
            header.update(
                primes=primes,
                nonzero=[int(u) for u in np.count_nonzero(acc, axis=0)],
                numerator_sha256=sha256(payload).hexdigest(),
            )
            (case / "header.json").write_text(json.dumps(header, indent=1) + "\n")
            return
    raise ArithmeticError("exhausted primes")


def inputs():
    return {i: (G, A) for fam, i, G, A in complete.input_cases() if fam == "twistor"}


if __name__ == "__main__":
    from argparse import ArgumentParser

    p = ArgumentParser()
    p.add_argument("folder", type=Path)
    p.add_argument("index", type=int, nargs="+")
    p.add_argument("--threads", type=int, default=1)
    args = p.parse_args()
    cases = inputs()
    for index in args.index:
        r = complete.SeriesReduction(*cases[index])
        g = gi.GeometricPlan(r)
        s = First(r, args.threads)
        reconstruct(index, r, g, s, args.folder)

"""Propagate the strict differential with a last ordered wave through consecutive weights."""

import numpy as np
from calc import *
import tempfile
from itertools import groupby
from functools import lru_cache


def compress(T):
    # T is a concatenation of possible coefficient columns on the new preceding block.
    k, n = T.shape
    if not n or not k:
        return [], None
    R = ft.nmod_mat(T.tolist(), P)
    A, r = R.transpose().rref()
    if r == k:
        return list(range(k)), None
    if r == 0:
        return [], None
    C = np.array(A.tolist()[:r], dtype=np.int64).T
    J = [int(t.argmax()) for t in (C.T != 0)]
    assert np.array_equal(C[J], np.eye(r, dtype=np.int64))
    assert np.array_equal((C @ T[J]) % P, T % P)
    return J, C


def basis(D, eqns):
    if D == 0:
        return np.zeros((0, 0), dtype=np.int64)
    blocks = [x for x in eqns if len(x)]
    if not blocks:
        return np.eye(D, dtype=np.int64)
    A = np.concatenate(blocks, axis=0) % P
    R = ft.nmod_mat(A.tolist(), P)
    E, k = R.nullspace()
    V = np.array(E.tolist(), dtype=np.int64)[:, :k].copy()
    assert V.shape == (D, k) and not np.any((A @ V) % P)
    return V


def reducecols(source, T, dest):
    with open(source) as ist, open(dest, "w") as out:
        D, num = map(int, ist.readline().split())
        assert D == T.shape[0]
        print(T.shape[1], num, file=out)
        for j in range(num):
            orders = ist.readline()
            out.write(orders)
            count = int(orders.split()[-1])
            L = [ist.readline().split(maxsplit=D) for _ in range(count)]
            A = np.array([l[:-1] for l in L], dtype=np.int64)
            B = (A @ T) % P
            for l, b in zip(L, B, strict=True):
                print(*(int(x) for x in b), l[-1], end="", file=out)
        assert not ist.read().strip()


def block(w, incoming, h, nu, orig, cache_path, keep=True):
    st = time.monotonic()
    s = sum(nu)
    u = layer(h, s).get(nu, 0)
    inputs = []
    keys = []
    for mu, (K, name) in sorted(orig.items()):
        if not K:
            continue
        order = s + 1 - sum(mu)
        if order < 2 or not (L := choices(mu, order, nu)):
            continue
        C = [components(mu, l, order + 1) for l in L]
        m = max(a + b for c in C for (a, b, z), x, v in c)
        n = max(z + b for c in C for (a, b, z), x, v in c)
        lines = [f"{name} {order} {len(C)} {m} {n}"]
        for c in C:
            lines.append(str(len(c)))
            lines.extend(" ".join(map(str, (*a, *x, v))) for a, x, v in c)
        inputs.append("\n".join(lines))
        keys.extend([(*mu, k, i) for k in range(K) for i in range(len(L))])
    outpath = cache_path / f"{s}_{tok(nu)}.raw"
    mdata, D = F["mdata"](nu, h, 5 - h, sum(nu) + 1, 0)
    print("go", h, s, *nu, "d", D, len(keys), flush=True, file=sys.stderr)
    i = mdata.index("\n")
    w.stdin.write(mdata[: i + 1])
    text = mdata[i + 1 :].splitlines()
    nlast = int(mdata[:i].split()[3])
    j = len(text) - nlast
    w.stdin.write("\n".join(text[:j]) + "\n")
    w.stdin.write(f"{u if keep else -1} {outpath} {len(inputs)}\n")
    if inputs:
        w.stdin.write("\n".join(inputs) + "\n")
    if nlast:
        w.stdin.write("\n".join(text[j:]) + "\n")
    w.stdin.flush()
    n, d, r, extra, g = map(int, w.stdout.readline().split())
    assert n == 5 and d == D and extra == len(keys)
    rows = np.array(
        [list(map(int, w.stdout.readline().split())) for _ in range(g)], dtype=np.int64
    ).reshape((g, extra))
    if u:
        assert prev(h)[nu] == (d, d - u - r, r, u), (h, nu, d, u, r, prev(h)[nu])
    a = 0 if d == r + u else F["rank"](incoming, nu, h - 1, 5 - h, s + 1, 0)[1]
    assert d == a + r + u, (h, nu, d, a, r, u)
    print(
        "finished",
        h,
        s,
        *nu,
        "in",
        round(time.monotonic() - st, 2),
        "s",
        resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
        flush=True,
        file=sys.stderr,
    )
    return u, d, a, r, keys, rows, outpath


def convolve(orig, mats, h, lam, s, keep):
    labels = []
    for mu, D in layer(h, s).items():
        for j in range(len(choices(mu, sum(lam) + 1 - s, lam))):
            for k in range(D):
                labels.append((mu, k, j))
    N = orig[0] + len(labels)
    if not N:
        return 0, {}, 0
    old = orig[1]
    X = {}
    constraints = []
    for nu, (U, d, a, r, keys, rows, path_) in mats.items():
        for j in range(len(choices(nu, sum(lam) + 1 - s, lam))):
            C = np.zeros((U + len(keys), N), dtype=np.int64)
            for k in range(U):
                C[k, orig[0] + labels.index((nu, k, j))] = 1
            for t, key in enumerate(keys):
                mu = key[:3]
                _, _, _, k, i = key
                if mu not in old:
                    continue
                m = sum(lam) + 1 - sum(mu)
                act = recouple(mu, m, lam, s + 1 - sum(mu)).get((nu, i, j))
                if not act:
                    continue
                for z, v in enumerate(act):
                    if v:
                        C[t + U, : orig[0]] += v * old[mu][z][k]
            C %= P
            if rows.shape[0]:
                constraints.append((rows @ C[U:]) % P)
            if keep and d:
                X.setdefault(nu, {})[j] = C
    V = basis(N, constraints)
    if not keep or V.shape[1] == 0:
        return V.shape[1], {}, N
    aug = {}
    for mu, rows in old.items():
        aug[mu] = {j: (Z @ V[: orig[0]]) % P for j, Z in rows.items()}
    for nu, rows in X.items():
        aug[nu] = {j: (Z @ V) % P for j, Z in rows.items()}
    return V.shape[1], aug, N


def prepare(s, states, sources, folder):
    compressed = {}
    for mu, (K, file) in sorted(sources.items()):
        slots = [z for n, Y in states.values() if mu in Y for z in Y[mu].values()]
        if not slots:
            continue
        T = np.concatenate(slots, axis=1)
        assert T.shape[0] == K
        J, C = compress(T)
        if J:
            if C is not None:
                dest = folder / f"{s}_{tok(mu)}.red"
                reducecols(file, C, dest)
                file = dest
            compressed[mu] = (len(J), file)
        for n, Y in states.values():
            if mu not in Y:
                continue
            if J:
                Y[mu] = {j: v[J, :] for j, v in Y[mu].items()}
            else:
                del Y[mu]
    return compressed


def run_chain(h, end, first=0, e0=-100, e1=100, label=""):
    initial = min(map(sum, prev(h)))
    folder = data / ("pass" + str(h) + label)
    folder.mkdir(parents=True, exist_ok=True)
    cells = sorted(
        t
        for t in F["candidates"](prev(h), 0, 9, 12)
        if (not first or t[0] == first) and e0 <= sum(t) <= e1
    )
    states = {lam: (0, {}) for lam in cells}
    sources = {}
    t0 = time.monotonic()
    with (
        worker() as w,
        subprocess.Popen(
            [str(here.parents[1] / f"compact{P}")],
            stdin=subprocess.PIPE,
            stdout=subprocess.PIPE,
            text=True,
        ) as incoming,
    ):
        for s in range(initial, end + 1):
            mats = {}
            active = set(layer(h, s))
            for mu in sources:
                active.update(prodL(mu, s - sum(mu) + 1))
            eligible = [
                nu
                for nu in sorted(active)
                if any(
                    choices(nu, sum(a) + 1 - s, a)
                    for a in cells
                    if states[a][0] or nu in layer(h, s)
                )
            ]
            for nu in eligible:
                entry = block(w, incoming, h, nu, sources, folder, s < end)
                mats[nu] = entry
                u, d, a, r, keys, rows, name = entry
                print(
                    "block", h, s, *nu, d, a, r, u, len(keys), rows.shape[0], flush=True
                )
            for nu, (u, d, a, r, keys, rows, name) in mats.items():
                if d and (u or keys):
                    sources[nu] = u + len(keys), name
            rem = 0
            total = 0
            surv = 0
            for lam in cells:
                nxt, Y, n = convolve(states[lam], mats, h, lam, s, s < end)
                states[lam] = nxt, Y
                print("cell", h, s, *lam, n, nxt)
                total += n
                rem += nxt
                surv += int(nxt > 0)
            print("quotient", h, s, total, rem, surv, flush=True)
            print(
                "quotient",
                h,
                s,
                total,
                rem,
                surv,
                "time",
                round(time.monotonic() - t0, 2),
                file=sys.stderr,
                flush=True,
            )
            if s < end:
                sources = prepare(s, states, sources, folder)
                print(
                    "compressed",
                    h,
                    s,
                    len(sources),
                    sum(q[0] for q in sources.values()),
                    max((q[0] for q in sources.values()), default=0),
                    flush=True,
                )
        incoming.stdin.close()
        w.stdin.close()
        assert incoming.wait() == w.wait() == 0


if __name__ == "__main__":
    assert __debug__
    opts = list(map(int, sys.argv[1:])) or [3, 5]
    assert opts[0] == 3 and 1 <= opts[1] <= 6
    base = here.parents[1]
    if not (base / "compact.cpp").exists() or not (base / f"compact{P}").exists():
        subprocess.run(
            [sys.executable, "-B", str(base / "compact.py"), str(P)],
            cwd=base,
            check=True,
        )
    orig = Path.cwd()
    with tempfile.TemporaryDirectory() as tmp:
        try:
            os.chdir(tmp)
            subprocess.run(
                [sys.executable, "-B", str(here / "build.py"), str(P)], check=True
            )
            run_chain(*opts)
        finally:
            os.chdir(orig)

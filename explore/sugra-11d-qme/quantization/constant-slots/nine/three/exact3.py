"""Integer outgoing rank on the last unresolved label-symmetry summands."""

from exchange import *
import flint, time


def compile_exact():
    if not (base / "sample.cpp").exists():
        subprocess.run([sys.executable, "-B", "point-exact.py"], cwd=base, check=True)
    if not (here / "exchange.cpp").exists():
        build()
    s = (base / "sample.cpp").read_text().split("int main()")[0]
    s = s.replace("int(gen() % 7) - 3", "int(gen() % 5) - 2")
    s = s.replace("6*d+60", "15*d+150")
    s = s.replace(
        "if (ok)\n        perms.push_back(q);",
        """if (ok){
        perms.push_back(q);
        if(orders[n-2]==orders[n-1]){
           W other=q;swap(other[n-2],other[n-1]);perms.push_back(other);
        }
      }""",
    )
    s = s.replace("int s = sign(q, n);", "int s = sign(q, n)*(q[n-2]==n-1?-LABEL:1);")
    s = s.replace("return md(x);", "return x;")
    s = s.replace("a[2] * b[2]) % P;", "a[2] * b[2]);")
    i = s.index("  int act(")
    j = s.index("\n};", i)
    s = (
        s[:i]
        + s[i:j]
        .replace("int act(", "long long act(")
        .replace("int r[33] = {1}, h = 0;", "long long r[33] = {1}; int h = 0;")
        .replace("int numer = 1;", "long long numer = 1;")
        .replace(" % P;", ";")
        + s[j:]
    )
    b = (here / "exchange.cpp").read_text()
    b = b[b.index("int main()") :]
    b = b.replace(
        "Elim el(d);",
        """vector<Slot> target(b);int nt=0;
    for(auto &T:target){T.setup(n+1,nt,h+1);nt+=T.d;}
    cout<<nt<<" "<<d<<"\\n";""",
    )
    i = b.index("      W m{};")
    j = b.index("      // The bracket", i)
    b = (
        b[:i]
        + """      Slot &T=target[z];
      W m=T.orders;
"""
        + b[j:]
    )
    b = b.replace(
        "if(swaplabel){swap(q[n-2]",
        "if(swaplabel&&ord[n-2]==ord[n-1])continue; if(swaplabel){swap(q[n-2]",
    )
    b = b.replace("if(swaplabel)s*=-LABEL;", "if(swaplabel||perm[n-2]==n-1)s*=-LABEL;")
    i = b.index("      int lost = 0;")
    j = b.index("        for (auto &v : terms)", i)
    b = (
        b[:i]
        + """      for(auto &w:T.samples) {
        vector<long long> r(d);
"""
        + b[j:]
    )
    b = b.replace("md(-z0 * w.u[x][j]);", "-z0 * w.u[x][j];").replace(
        "z1 * w.u[y][j] % P;", "z1 * w.u[y][j];"
    )
    i = b.index("        for (auto &v : r)")
    b = (
        b[:i]
        + """        for(auto v:r)cout<<v<<" ";
        cout<<"\\n";
      }
    }
    cout.flush();
  }
}
"""
    )
    (here / "exact3.cpp").write_text(s + b)
    for k in (-1, 1):
        subprocess.run(
            [
                "c++",
                "-O3",
                "-std=c++20",
                "-ftrapv",
                "-DPRIME=1009",
                f"-DLABEL={k}",
                str(here / "exact3.cpp"),
                "-o",
                str(here / f"exact3-{k}"),
            ],
            check=True,
        )


def size(mu, h, m, k):
    if m[-1] > m[-2]:
        return f["msize"](mu, m, h)
    if m[-1] < m[-2]:
        return 0
    total = 0
    for a, x in f["coeff"](m[:h]).items():
        for b, y in adams(m[-1]).items():
            z = tuple(v + w + 2 - j for j, (v, w) in enumerate(zip(a, b)))
            if len(set(z)) != 3:
                continue
            i, j, l = sorted(z, reverse=True)
            if (i - 2, j - 1, l) != mu:
                continue
            total += x * y * (-1) ** sum(v < w for v, w in combinations(z, 2))
    d = f["msize"](mu, m, h)
    assert d >= abs(total) and (d + k * total) % 2 == 0
    return (d + k * total) // 2


def setup(mu, h, k):
    M = {
        m: d
        for m in f["Mprofiles"](mu, h, 2, sum(mu) + 1, 0)
        if (d := size(mu, h, m, k))
    }
    text = []
    for m, d in M.items():
        C = cols(mu, m)
        assert len(C) >= d
        text.append(" ".join(map(str, (*m, d, len(C)))))
        text.extend(C)
    return len(M), sum(M.values()), "\n".join(text)


def exact(mu, k, n, v, x):
    t = time.monotonic()
    a, N, A = setup(mu, 3, k)
    b, V, B = setup(mu, 4, k)
    assert (N, V) == (n, v), (mu, k, N, V, n, v)
    source = f"5 3 {a} {b} {N}\n{A}\n{B}\n"
    result = subprocess.run(
        [str(here / f"exact3-{k}")],
        input=source,
        text=True,
        stdout=subprocess.PIPE,
        check=True,
    )
    values = list(map(int, result.stdout.split()))
    assert values[:2] == [v, n]
    C = flint.fmpz_mat(v, n, values[2:])
    rank = C.rank()
    print("rational", *mu, k, n, v, rank, round(time.monotonic() - t, 2), flush=True)
    assert rank == x


if __name__ == "__main__":
    if not (here / "exact3-1").exists() or "--build" in sys.argv:
        compile_exact()
    for line in (here / "exchange.log").read_text().splitlines():
        z = list(map(int, line.split()[1:]))
        if not (z[-1] and z[-2]):
            continue
        mu = tuple(z[:3])
        exact(mu, z[3], z[8], z[10], z[9])

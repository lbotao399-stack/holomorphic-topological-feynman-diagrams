"""Compare the entire signed three-point table to four-point polynomial interpolation."""

from collections import Counter, defaultdict
from itertools import permutations
from hashlib import sha256
from pathlib import Path
from tempfile import TemporaryDirectory
import subprocess, json
from flint import fmpz_mat
import networkx as nx
import soft

p = 1000000007
raw = soft.HERE.parent / "color-spans/values.cpp"


def frame(edges):
    # Choose an independent tree, in reverse edge order.
    distinct = set(edges)
    assert len(distinct) == 19
    tree = nx.Graph()
    tree.add_nodes_from(range(14))
    chords = []
    for u, v in reversed(edges):
        if nx.has_path(tree, u, v):
            chords.append((u, v))
        else:
            tree.add_edge(u, v)

    def path(a, b, closing=False):
        way = nx.shortest_path(tree, a, b)
        arc = set(zip(way, way[1:]))
        if closing:
            arc.add((b, a))
        return [int((u, v) in arc) - int((v, u) in arc) for u, v in edges]

    basis = [path(v, u, True) for u, v in chords]
    incidence = [[int(i == a) - int(i == b) for a, b in edges] for i in range(13)]
    if fmpz_mat(incidence + basis).det() < 0:
        basis[0] = [-x for x in basis[0]]
    return basis + [path(i, 13) for i in range(10, 13)]


def charges(color, slots, h):
    # For the assignment w the pullback of v is the momentum at a designated slot.
    # Select the two matrix products by multiplying the two paths in label order.
    out = [[0] * 7 for _ in range(2)]
    for w in permutations(range(4)):
        if w[h]:
            continue
        for row in color["bare"]:
            tr = row["trace"]
            label = [tuple(w[i] for i in term) for term in tr]
            if len(label) == 1:
                if not all(
                    (x + 1) % 4 == y for x, y in zip(label[0], label[0][1:] + label[0][:1])
                ):
                    continue
                k = 1
            else:
                if not all((x ^ y) == 1 for x, y in label):
                    continue
                k = 2
            vec = soft.mom[slots.index(w.index(k))]
            for d, c in row["rank_coefficients"]:
                for a in (0, 1):
                    out[a][d] += soft.parity(w) * vec[a] * c * (1 if k == 1 else -1)
    return out


def checks(info, cores, temp):
    # Raw density interpolation with the same positions as point 0 of soft.py.
    # Evaluate every isomorphism separately, giving access to both orientations.
    body = raw.read_text().split("int main()")[0]
    body = body.replace("constexpr int source[4][2]={{1,0},{0,1},{1,1},{-2,-2}};", "").replace(
        "F density(", "int source[4][2];\nF density("
    )
    main = """
int main() {
    prepare();
    constexpr int coef[7]={0,-360,450,-400,225,-72,10}; // -60 times derivative
    int perm[4];
    int id;
    while(std::cin>>id){
        for(auto &r:cycle)for(auto &x:r){int n;std::cin>>n;x=n;}
        for(auto &r:flow)for(auto &x:r){int n;std::cin>>n;x=n;}
        for(auto &x:t)std::cin>>x.v;
        for(auto &u:perm)std::cin>>u;
        assert(std::cin);
        solve();
        std::cout<<id;
        for(int a=0;a<2;++a){
            F total=0;
            for(int j=0;j<7;++j){
                source[0][0]=a?0:j;source[0][1]=a?j:0;
                source[1][0]=source[2][1]=1;source[1][1]=source[2][0]=0;
                source[3][0]=-1-source[0][0];source[3][1]=-1-source[0][1];
                auto z=density(perm);
                if(j==0)assert(!z.v);
                total+=F(coef[j])*z;
            }
            std::cout<<" "<<total.v;
        }
        std::cout<<"\\n";
    }
}
"""
    temp = Path(temp)
    (temp / "raw.cpp").write_text(body + main)
    subprocess.run(
        ["g++", "-std=c++17", "-O3", "-o", str(temp / "raw"), str(temp / "raw.cpp")], check=True
    )
    graphs = soft.load("graphs_10")
    colors = soft.load("six_loop_colors")
    index = {k: j for j, k in enumerate(sorted(info))}
    pending = []
    maps = {}
    with (temp / "raw.in").open("w") as stream:
        for g, co in zip(graphs, colors, strict=True):
            gr = g["core"]
            chains = g["chains"]
            edges = [(a, b) for c in chains for a, b in zip(c, c[1:])]
            mat = sum(frame(edges), [])
            if gr not in maps:
                maps[gr] = soft.maps(chains)
            for h in range(4):
                all_transports = list(soft.placements(chains, gr, maps[gr], h, check=True))
                for k, e, slots, _, perm in all_transports:
                    j = index[k]
                    t = [
                        1
                        + ((17 * j + 491 * i + 83 * i * i) * (129 + 193 * i + 13 * i * j)) % 50003
                        for i in range(1, 19)
                    ]
                    duplicate = t[e]
                    tt = [t[n] for n in perm]
                    pair = [i for i, r in enumerate(perm) if r == e]
                    assert len(pair) == 2
                    tt[pair[0]] = duplicate * pow(3, -1, p) % p
                    tt[pair[1]] = 2 * tt[pair[0]] % p
                    order = (h,) + slots
                    print(
                        len(pending), *(mat + tt + [order.index(i) for i in range(4)]), file=stream
                    )
                    pending.append((j, duplicate * (16 // g["aut"]), charges(co, slots, h)))
    want = defaultdict(Counter)
    with (temp / "raw.in").open() as f:
        result = subprocess.run(
            [str(temp / "raw")], stdin=f, capture_output=True, text=True, check=True
        )
    lines = result.stdout.splitlines()
    assert len(lines) == len(pending)
    for idx, line in enumerate(lines):
        i, x, y = map(int, line.split())
        assert i == idx
        j, mult, (a, b) = pending[i]
        for d in range(7):
            want[j][d] += mult * (a[d] * x + b[d] * y)
    lines = []
    for j, ((g, m), row) in enumerate(sorted(info.items())):
        _, edges = soft.census.expanded_graph(cores[g], [1 + k for k in m], 10)
        _, C, f = soft.frame(edges)
        rows = [[row[e, a][d] for e in range(18) for a in range(2)] for d in range(7)]
        lines.append(" ".join(map(str, [j] + sum(C + f + rows, []))))
    have, _ = soft.modular(lines, 1)
    for j, vs in have.items():
        for d, a in enumerate(vs[0]):
            assert (a * 60 - want[j][d]) % p == 0, (j, d, a, want[j][d] % p)
    print(
        json.dumps(
            dict(
                modulus=p,
                original=len(graphs),
                transports=len(pending),
                density_evaluations=14 * len(pending),
                compared=len(have) * 7,
                sha256=sha256(result.stdout.encode()).hexdigest(),
            ),
            indent=2,
        )
    )


if __name__ == "__main__":
    data, cores, _ = soft.collect()
    with TemporaryDirectory() as tmp:
        checks(data, cores, tmp)

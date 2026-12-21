#define MIXED_LIBRARY
#include "mixed.cpp"
using U = unsigned short;
struct Part {
    int n, b, w;
    vector<U> T;
};
// Independent lowering blocks. Write free coordinates and both source bases.
struct Basis {
    int dim = 0;
    Basis(int l) {
        ifstream f("H" + to_string(l));
        int z;
        f >> z;
        ofstream free("F" + to_string(l)), maps("T" + to_string(l), ios::binary);
        int raw = 0;
        bool save = l == 0 || l == 1;

        while (z--) {
            int n, m;
            f >> n >> m;
            assert(n >= m);
            Part B{n, dim, n - m};

            Elim S(n, m);
            vector<Vec> vv(n);
            for (int i = 0; i < n; i++) {
                int a;
                f >> a;
                while (a--) {
                    int k, x;
                    f >> k >> x;
                    vv[i].emplace_back(k, (x + P) % P);
                }
                S.add(i, vv[i]);
            }
            vector<U> zeros(m);
            S.width = 1;
            S.rhs = zeros.data();
            int r = S.solve();
            assert(r == m && int(S.history.size()) == m);
            int w = B.w;
            B.T.resize(n * w);
            vector<bool> pivot(n);
            for (auto &[a, v] : S.history)
                pivot[a] = true;
            for (int i = 0; i < n; i++) {
                if (!pivot[i]) {
                    free << raw + i << " " << dim << "\n";
                    B.T[i * w + dim - B.b] = 1;
                    dim++;
                }
            }
            for (int i = m - 1; i >= 0; i--) {
                auto &[u, v] = S.history[i];
                int c = 0;
                for (auto [j, x] : v)
                    if (j == u)
                        c = inv[x];
                assert(c);
                for (auto [j, x] : v)
                    if (j != u) {
                        x = (P - x) * c % P;
                        for (int k = 0; k < w; k++)
                            B.T[u * w + k] = (B.T[u * w + k] + x * B.T[j * w + k]) % P;
                    }
            }
            vector<U> test(m * w);
            for (int i = 0; i < n; i++)
                for (auto [j, x] : vv[i])
                    for (int k = 0; k < w; k++)
                        test[j * w + k] = (test[j * w + k] + x * B.T[i * w + k]) % P;
            for (auto x : test)
                assert(!x);
            raw += n;
            if (save) {
                int x[3] = {n, w, B.b};
                maps.write((char *)x, 12);
                maps.write((char *)B.T.data(), 2 * n * w);
            }
        }
    }
};

vector<Vec> d0;
int rank_of(vector<U> &A, int m, int n) {
    vector<U *> rows(m);
    vector<pair<int, int>> row_length;
    for (int j = 0; j < m; j++) {
        auto b = A.data() + j * n;
        row_length.emplace_back(n - count(b, b + n, 0), j);
    }
    sort(row_length.begin(), row_length.end());
    for (int j = 0; j < m; j++)
        rows[j] = A.data() + row_length[j].second * n;
    int rank = 0;
    for (int j = 0; j < n && rank < m; j++) {
        int i = rank;
        while (i < m && !rows[i][j])
            i++;
        if (i == m)
            continue;
        swap(rows[i], rows[rank]);
        const U *__restrict p = rows[rank];
        int f = inv[p[j]];
        for (int h = rank + 1; h < m; h++) {
            U *__restrict b = rows[h];
            if (!b[j])
                continue;
            int u = (P - b[j]) * f % P;
            for (int k = j + 1; k < n; k++)
                b[k] = (b[k] + u * p[k]) % P;
        }
        rank++;
    }
    return rank;
}
int process(int k, int n, int target, int constraints, int raw, int first) {
    int m = target + constraints;
    vector<U> A(n * m);
    ifstream f("D" + to_string(k)), map("T" + to_string(k), ios::binary);
    int x[3], read = 0, w = 0;
    while (map.read((char *)x, 12)) {
        int N = x[0], C = x[1], o = x[2];
        assert(o == w);
        w += C;
        vector<U> T(N * C);
        assert(map.read((char *)T.data(), N * C * 2));
        for (int i = 0; i < N; i++) {
            int count;
            assert(f >> count);
            read++;
            while (count--) {
                int j, v;
                assert(f >> j >> v);
                if (j < 0)
                    j = target - 1 - j;
                assert(j >= 0 && j < m);
                for (int s = 0; s < C; s++) {
                    U &a = A[j * n + o + s];
                    a = (a + v * T[i * C + s]) % P;
                }
            }
        }
    }
    assert(read == raw && w == n && !(f >> read));

    // Project incoming columns to the kernel of the contraction constraints.
    // Row operations in the span of those constraints leave the restricted
    // incoming map unchanged. Check the product against the entire second map.
    if (!k) {
        for (int j = target; j < m; j++) {
            auto row = A.data() + j * n;
            int i = 0;
            while (i < n && !row[i])
                i++;
            assert(i < n);
            int g = inv[row[i]];
            for (int h = 0; h < m; h++)
                if (h != j) {
                    auto p = A.data() + h * n;
                    int x = (P - p[i]) * g % P;
                    if (x)
                        for (int l = i; l < n; l++)
                            p[l] = (p[l] + x * row[l]) % P;
                }
        }
        d0.clear();
        d0.resize(target);
        for (int j = 0; j < target; j++)
            for (int i = 0; i < n; i++)
                if (A[j * n + i])
                    d0[j].emplace_back(i, A[j * n + i]);
    } else {
        assert(int(d0.size()) == n);
        for (int j = 0; j < m; j++) {
            vector<long long> acc(first);
            for (int i = 0; i < n; i++)
                if (A[j * n + i]) {
                    for (auto [h, v] : d0[i])
                        acc[h] += v * A[j * n + i];
                }
            for (auto v : acc)
                assert(v % P == 0);
        }
    }
    return rank_of(A, m, n);
}
int main(int argc, char **argv) {
    for (int i = 1; i < P; i++)
        for (int j = 1; j < P; j++)
            if (i * j % P == 1)
                inv[i] = j;
    assert(argc >= 2);
    if (string(argv[1]) == "basis") {
        for (int i = 0; i < 5; i++)
            Basis B(i);
        return 0;
    }
    assert(string(argv[1]) == "rank" && argc == 12);
    int n[5], raw[5];
    for (int i = 0; i < 5; i++) {
        raw[i] = stoi(argv[2 + 2 * i]);
        n[i] = stoi(argv[3 + 2 * i]);
    }
    int r = process(0, n[0], n[1], n[3], raw[0], n[0]);
    int s = process(1, n[1], n[2], n[4], raw[1], n[0]);
    cout << "augmented ranks " << r << " " << s << " restricted incoming " << r - n[3]
         << " product zero bound " << n[1] - s - r + n[3] << endl;
}

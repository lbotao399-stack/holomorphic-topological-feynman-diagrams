#define MIXED_LIBRARY
#include "mixed.cpp"
#include <random>

using Mat = vector<Vec>;
using Idx = unordered_map<Word, int, Hash>;
struct Rule {
    int g = -1, c = 0;
    bool more = false;
};
unordered_map<uint64_t, Rule> ops[8];

void load_ops() {
    // Key length distinguishes a leading zero (the S test).
    auto save = [](const vector<int> &v, int g, int c) {
        uint64_t key = 0;
        for (int i = 0; i < v.size(); i++) {
            key = (key << 8) | v[i];
            auto &rule = ops[i + 1][key];
            if (i + 1 < v.size())
                rule.more = true;
            else {
                assert(rule.g < 0);
                rule.g = g;
                rule.c = c;
            }
        }
    };
    for (int i = 0; i < n; i++)
        for (int j = i + 1; j < n; j++) {
            auto [c, g] = table[i][j];
            if (c)
                save({i, j}, g, c);
        }
    ifstream f("ops");
    int count, g, c;
    while (f >> count) {
        assert(count >= 2 && count <= 7);
        vector<int> a(count);
        for (int &v : a)
            f >> v;
        f >> g >> c;
        save(a, g, c);
    }
}

struct Test {
    int full, g, v, lo, hi, K, lmin, lmax, N, r0, r1;
    // 0 denotes a fixed-pole string. 1 uses the full scalar and
    // primitive modules at degree 17, 2 a shifted scalar. The other
    // positive modes are the ordinary degree of an adjacent test.
    bool ordinary() const { return full == 1 || full == 16 || full == 18; }
    int degree() const { return full >= 16 ? full : 17; }
    bool primitive() const {
        return ordinary() && g == 2;
    }
};
struct Block {
    int n, L, E, off[3];
    Words W[3];
};
struct Basis {
    int size[3] = {};
    vector<Block> groups;
};

// The last five bytes are inverse exponents minus one, the coefficient
// string position shifted by 100, and the primitive E flag.
Basis basis(const Test &q, bool read) {
    Basis out;
    for (int L = q.lmax; L >= q.lmin; L--)
        for (int r = 0; r <= (q.full ? 12 - L : 0); r++)
            for (int E = 0; E <= q.primitive(); E++) {
                Block z;
                z.L = L;
                z.n = r;
                z.E = E;
                int m = L + r, g = q.g + E;
                int low = q.full ? -int(q.primitive()) : q.lo,
                    high = q.full ? int(q.primitive()) : q.hi;
                int mid = q.ordinary() ? (g == 0 ? -3 : g == 2 ? -4 : g == 3 ? -5 : -6) : q.v;
                for (int dr = -1; dr <= 1; dr++) {
                    int degree = dr + 1;
                    z.off[degree] = out.size[degree];
                    for (int A = 0; A <= r; A++)
                        for (int C = 0; A + C <= r; C++)
                            for (int t = low; t <= high; t++)
                                for (int j = 0; j < 4; j++) {
                                    int B = r - A - C, a = j & 1, b = j >> 1;
                                    int e = 33 - q.degree() + g - dr + a + b, k = q.K - E + dr - a - b;
                                    if (k < 0 || 2 * m + k > e)
                                        continue;
                                    int x = 10 - 2 * t + 2 * A - 2 * C - 2 * a + 2 * b;
                                    int Z = 5 - mid + 3 * t - 2 * A + B + 4 * C + 3 * a - 2 * b;
                                    if (!read) {
                                        want.emplace(key1(e, k, m, x, Z), false);
                                        continue;
                                    }
                                    auto it = blocks.find(key2(e, k, m, x, Z, x + Z - (e + k) / 2));
                                    if (it == blocks.end())
                                        continue;
                                    for (const auto &w : it->second) {
                                        Word u;
                                        int p = 0;
                                        if (a)
                                            u.w[p++] = 0;
                                        if (b)
                                            u.w[p++] = 1;
                                        assert(p + k + m <= 15);
                                        for (int i = 0; i < k + m; i++)
                                            u.w[p++] = w.w[i];
                                        u.w[15] = A;
                                        u.w[16] = B;
                                        u.w[17] = C;
                                        u.w[18] = 100 + t;
                                        u.w[19] = E;
                                        z.W[degree].push_back(u);
                                    }
                                }
                    out.size[degree] += z.W[degree].size();
                }
                if (!z.W[0].empty() || !z.W[1].empty() || !z.W[2].empty())
                    out.groups.push_back(std::move(z));
            }
    return out;
}

Mat matrix(const Test &q, const Basis &B, int degree) {
    Idx idx;
    for (const Block &a : B.groups)
        for (int j = 0; j < a.W[degree].size(); j++) {
            auto ins = idx.emplace(a.W[degree][j], a.off[degree] + j);
            assert(ins.second);
        }
    Mat out(B.size[degree + 1]);
    for (const Block &a : B.groups) {
        int k = q.K + degree - a.E, m = a.L + a.n, len = k + m;
        for (int ii = 0; ii < a.W[degree + 1].size(); ii++) {
            auto &w = a.W[degree + 1][ii];
            Vec &v = out[a.off[degree + 1] + ii];
            int t = int(w.w[18]) - 100;
            auto add = [&](const Word &z, int c) {
                c %= P;
                if (c < 0)
                    c += P;
                if (!c)
                    return;
                auto it = idx.find(z);
                assert(it != idx.end() && it->second >= a.off[degree]);
                v.emplace_back(it->second, c);
            };
            // E is placed after the other exterior tests. [S,V1]=-E+6aS.
            // The 6aS term is in the ordinary operation table.
            if (q.primitive() && !a.E && k >= 2 && w.w[0] == 0 && w.w[1] == 1) {
                Word z = w;
                z.w[19] = 1;
                for (int j = 0; j < len; j++)
                    z.w[j] = j + 2 < len ? w.w[j + 2] : 0;
                add(z, k % 2 ? 1 : -1);
            }
            if (a.E && a.L > q.lmin) {
                int s = k % 2 ? -1 : 1;
                if (t) {
                    Word z = w;
                    z.w[19] = 0;
                    z.w[16]++;
                    add(z, -2 * t * s);
                }
                if (t < 1) {
                    Word z = w;
                    z.w[19] = 0;
                    z.w[15]++;
                    z.w[18]++;
                    add(z, 2 * (1 - t) * s);
                }
                if (t > -1) {
                    Word z = w;
                    z.w[19] = 0;
                    z.w[17]++;
                    z.w[18]--;
                    add(z, -2 * (1 + t) * s);
                }
            }
            for (int i = 0; i < k; i++) {
                // The shear action on Laurent monomials is dual to h_j
                // multiplication and d/dh_j. Include the coefficient string.
                if (w.w[i] < 2) {
                    Word u = w;
                    for (int j = i; j < len; j++)
                        u.w[j] = w.w[j + 1];
                    int A = w.w[15], b = w.w[16], C = w.w[17], s = i % 2 ? -1 : 1;
                    if (!w.w[i]) {
                        int h = q.full ? int(q.primitive()) : q.hi;
                        if (t < h) {
                            auto z = u;
                            z.w[18]++;
                            add(z, q.full ? h - t : 1);
                        }
                        if (A) {
                            auto z = u;
                            z.w[15]--;
                            z.w[16]++;
                            add(z, -A);
                        }
                        if (b) {
                            auto z = u;
                            z.w[16]--;
                            z.w[17]++;
                            add(z, -2 * b);
                        }
                    } else if (q.full && a.L > q.lmin) {
                        auto z = u;
                        z.w[15]++;
                        add(z, s * (4 * (A + 2) + 2 * (b + 1) - 4 * (C + 1) - 4 * t));
                        if (C) {
                            auto z = u;
                            z.w[16] += 2;
                            z.w[17]--;
                            add(z, s * C);
                        }
                        if (t > -int(q.primitive())) {
                            auto z = u;
                            z.w[16]++;
                            z.w[18]--;
                            add(z, -s * (1 + t));
                        }
                    }
                }
                // Select a vector, an optional second vector, a subset of
                // symmetric slots and a multiset of powers of normal variables.
                for (int j = i + 1; j <= k; j++) {
                    bool second = j < k;
                    uint64_t key = w.w[i];
                    int skip = 1 << i;
                    if (second) {
                        key = (key << 8) | w.w[j];
                        skip |= 1 << j;
                    }
                    auto rec = [&](auto &&self, int d, int from, int mask, uint64_t code,
                                   unsigned b) -> void {
                        auto it = ops[d].find(code);
                        if (it == ops[d].end())
                            return;
                        auto [g, c, more] = it->second;
                        if (c) {
                            Word z;
                            for (int l = 0; l < 3; l++)
                                z.w[15 + l] = w.w[15 + l] + ((b >> (8 * l)) & 255);
                            z.w[18] = w.w[18];
                            z.w[19] = w.w[19];
                            int sign = second ? (i + j + 1) % 2 : i % 2, p = 0;
                            bool ins = false, dup = false;
                            for (int l = 0; l < len; l++)
                                if (!((mask >> l) & 1)) {
                                    if (second && w.w[l] == g) {
                                        dup = true;
                                        break;
                                    }
                                    if (!ins && w.w[l] > g) {
                                        if (second)
                                            sign ^= p % 2;
                                        z.w[p++] = g;
                                        ins = true;
                                    }
                                    z.w[p++] = w.w[l];
                                }
                            if (!dup) {
                                if (!ins) {
                                    if (second)
                                        sign ^= p % 2;
                                    z.w[p++] = g;
                                }
                                assert(p <= 15);
                                add(z, sign ? -c : c);
                            }
                        }
                        if (!more || d >= a.L - q.lmin + 2)
                            return;
                        for (int l = from; l < len; l++)
                            self(self, d + 1, l + 1, mask | (1 << l), (code << 8) | w.w[l], b);
                        if (q.full)
                            for (int l = max(0, from - len); l < 3; l++)
                                self(self, d + 1, len + l, mask, (code << 8) | (n + l),
                                     b + (1u << (8 * l)));
                    };
                    rec(rec, 1 + int(second), k, skip, key, 0);
                }
            }
            canonical(v);
        }
    }
    return out;
}
using U = unsigned short;
int dense_rank(vector<U> &A, int m, int n) {
    vector<U *> rows(m);
    for (int i = 0; i < m; i++)
        rows[i] = A.data() + i * n;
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
inline void axpy(U *__restrict dst, const U *__restrict src, int c, int R) {
    for (int i = 0; i < R; i++)
        dst[i] = (dst[i] + src[i] * c) % P;
}
// Sample the free columns after eliminating each diagonal block. Any
// independent residual columns give a certified extra rank. No generic-rank
// assertion is used. Recheck every sampled pivot equation.
int triangular(const vector<Block> &grp, const Mat &A, int i, int nlines, int R) {
    std::mt19937 generator(1771);
    vector<U> Y(nlines * R);
    vector<bool> pivot(nlines);
    int diag = 0;
    for (auto &a : grp) {
        int lo = a.off[i + 1], hi = lo + a.W[i + 1].size(), dl = a.off[i], dh = dl + a.W[i].size();
        if (lo == hi)
            continue;
        Elim S(hi - lo, dh - dl);
        for (int t = lo; t < hi; t++) {
            Vec v;
            for (auto [j, c] : A[t])
                if (j < dh) {
                    assert(j >= dl);
                    v.emplace_back(j - dl, c);
                }
            S.add(t - lo, v);
        }
        S.rhs = Y.data() + dl * R;
        S.width = R;
        int r = S.solve();
        S.row.clear();
        S.col.clear();
        diag += r;
        vector<U> tmp((hi - lo) * R);
        vector<bool> used(hi - lo);
        for (int t = 0; t < r; t++) {
            pivot[S.pr[t] + dl] = true;
            used[S.history[t].first] = true;
        }
        for (int t = 0; t < hi - lo; t++)
            if (!used[t])
                for (int j = 0; j < R; j++)
                    tmp[t * R + j] = generator() % P;
        for (int t = r - 1; t >= 0; t--) {
            auto &[k, h] = S.history[t];
            int p = 0;
            for (auto [j, c] : h)
                if (j == k)
                    p = inv[c];
            assert(p);
            axpy(&tmp[k * R], &Y[(S.pr[t] + dl) * R], p, R);
            for (auto [j, c] : h)
                if (j != k)
                    axpy(&tmp[k * R], &tmp[j * R], (P - c) * p % P, R);
        }
        vector<U> check(R);
        for (int t = 0; t < r; t++) {
            std::fill(check.begin(), check.end(), 0);
            for (auto [j, c] : S.history[t].second)
                axpy(check.data(), &tmp[j * R], c, R);
            for (int u = 0; u < R; u++)
                assert(check[u] == Y[(S.pr[t] + dl) * R + u]);
        }
        for (int t = lo; t < hi; t++)
            for (auto [j, c] : A[t])
                if (j >= dh)
                    axpy(&Y[j * R], &tmp[(t - lo) * R], P - c, R);
    }
    int a = 0;
    for (int j = 0; j < nlines; j++)
        if (!pivot[j]) {
            if (a != j)
                for (int k = 0; k < R; k++)
                    Y[a * R + k] = Y[j * R + k];
            a++;
        }
    assert(a == nlines - diag);
    Y.resize(a * R);
    int r = dense_rank(Y, a, R);
    return diag + r;
}
int main() {
    load_jets();
    load_ops();
    ifstream file("tests");
    Test q;
    vector<Test> tests;
    while (file >> q.full >> q.g >> q.v >> q.lo >> q.hi >> q.K >> q.lmin >> q.lmax >> q.N >> q.r0 >>
           q.r1) {
        tests.push_back(q);
        basis(q, false);
    }
    Word w;
    gen(w, 2, 0, 0, 0, 0, 0, 0);
    for (auto &test : tests) {
        auto B = basis(test, true);
        assert(B.size[1] == test.N);
        auto out = matrix(test, B, 0), in = matrix(test, B, 1);
        vector<int> sums(B.size[0]), seen;
        for (auto &v : in) {
            seen.clear();
            for (auto [j, x] : v)
                for (auto [k, y] : out[j]) {
                    sums[k] = (sums[k] + x * y) % P;
                    seen.push_back(k);
                }
            for (int j : seen)
                assert(!sums[j]);
        }
        int a = triangular(B.groups, out, 0, B.size[0], test.r0);
        int b = triangular(B.groups, in, 1, B.size[1], test.r1);
        assert(a + b <= test.N);
        cout << B.size[0] << " " << B.size[1] << " " << B.size[2] << " " << a << " " << b << endl;
    }
}

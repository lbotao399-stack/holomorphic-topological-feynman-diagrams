#include <algorithm>
#include <array>
#include <cassert>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <vector>
#ifdef NDEBUG
#error assertions must be enabled
#endif
using namespace std;
constexpr int P = 1009;
struct J {
    int e, x, z, odd, m;
    char g;
    int p, q;
};
J jets[256];
int n;
int inv[P];
pair<int, int> table[256][256];
struct Word {
    array<unsigned char, 20> w{};
    bool operator==(const Word &o) const {
        return w == o.w;
    }
};
struct Hash {
    size_t operator()(const Word &w) const {
        size_t h = 0x93b3324;
        for (int i = 0; i < 20; i++)
            h = (h ^ w.w[i]) * 1099511628211ull;
        return h;
    }
};
using Words = vector<Word>;
using Vec = vector<pair<int, int>>;
using Key = array<int, 6>;
unsigned key1(int e, int k, int m, int x, int z) {
    assert(e >= 0 && e < 32 && k >= 0 && k < 16 && m >= 0 && m < 16 && x >= -64 && x < 64 &&
           z >= -64 && z < 128);
    return e + (k << 5) + (m << 9) + ((x + 64) << 13) + ((z + 64) << 20);
}
size_t key2(int e, int k, int m, int x, int z, int u) {
    assert(u >= -64 && u < 64);
    return key1(e, k, m, x, z) + (size_t(u + 64) << 28);
}
unordered_map<unsigned, bool> want;
unordered_map<size_t, Words> blocks;
vector<Key> solve;

void gen(Word &w, int start, int e, int k, int m, int x, int z, int u) {
    unsigned id = key1(e, k, m, x, z);
    auto it = want.find(id);
    if (it != want.end()) {
        auto key = key2(e, k, m, x, z, u);
        if (it->second && !blocks.count(key))
            solve.push_back({e, k, m, x, z, u});
        blocks[key].push_back(w);
    }
    if (k + m >= 16)
        return;
    for (int i = start; i < n; i++) {
        auto &g = jets[i];
        if (e + g.e > 24) {
            if (g.odd) {
                while (i + 1 < n && jets[i + 1].odd)
                    i++;
                continue;
            }
            break;
        }
        if (e + k + g.e + g.odd > 30)
            continue;
        w.w[k + m] = i;
        gen(w, i + g.odd, e + g.e, k + g.odd, m + 1 - g.odd, x + g.x, z + g.z, u + g.m);
        w.w[k + m] = 0;
    }
}

void canonical(Vec &v) {
    sort(v.begin(), v.end());
    int z = 0;
    for (auto &c : v)
        if (z && v[z - 1].first == c.first)
            v[z - 1].second = (v[z - 1].second + c.second) % P;
        else
            v[z++] = c;
    v.resize(z);
    v.erase(remove_if(v.begin(), v.end(), [](auto x) { return !x.second; }), v.end());
}
void reduce(Vec &v, const Vec &row, Vec &t) {
    int c = v[0].second;
    t.clear();
    int i = 0, j = 0;
    while (i < (int)v.size() || j < (int)row.size()) {
        if (j == (int)row.size() || (i < (int)v.size() && v[i].first < row[j].first))
            t.push_back(v[i++]);
        else {
            int k = row[j].first, x = P * P - c * row[j++].second;
            if (i < (int)v.size() && v[i].first == k)
                x += v[i++].second;
            x %= P;
            if (x)
                t.emplace_back(k, x);
        }
    }
    v.swap(t);
}

#include <set>

// Sparse elimination using small Markowitz products. Switch to a bounded
// dense rectangle when fill makes the sparse representation expensive.
struct Elim {
    using M = unordered_map<int, int>;
    vector<M> col, row;
    long long total{};
    // Optional right-hand sides and triangular equations for the nonlinear replay.
    unsigned short *rhs = nullptr;
    int width = 0;
    vector<pair<int, Vec>> history;
    vector<int> pr;
    Elim(int n, int m) : col(n), row(m) {}
    void add(int i, const Vec &v) {
        for (auto [j, x] : v) {
            col[i].emplace(j, x);
            row[j].emplace(i, x);
            total++;
        }
    }
    int dense() {
        int n = 0, m = 0;
        vector<int> R(row.size(), -1);
        for (int i = 0; i < (int)row.size(); i++)
            if (!row[i].empty())
                R[i] = m++;
        for (auto &c : col)
            if (!c.empty())
                n++;

        if ((long long)n * m > 60000000) {
            if (total > 4500000)
                throw runtime_error("elimination fill limit");
            return -1;
        }
        vector<short> A(n * m);
        int q = 0;
        for (auto &c : col)
            if (!c.empty()) {
                for (auto [j, x] : c)
                    A[q * m + R[j]] = x;
                q++;
            }
        row.clear();
        col.clear();
        vector<short *> rows(n);
        for (int i = 0; i < n; i++)
            rows[i] = A.data() + i * m;
        int rank = 0;
        for (int j = 0; j < m && rank < n; j++) {
            int i = rank;
            while (i < n && !rows[i][j])
                i++;
            if (i == n)
                continue;
            swap(rows[i], rows[rank]);
            const short *__restrict a = rows[rank];
            int f = inv[a[j]];
            for (int h = rank + 1; h < n; h++) {
                short *__restrict b = rows[h];
                if (!b[j])
                    continue;
                int u = (P - b[j]) * f % P;
                for (int k = j + 1; k < m; k++)
                    b[k] = (b[k] + u * a[k]) % P;
            }
            rank++;
        }
        return rank;
    }

    int solve() {
        set<pair<int, int>> sq;
        for (int i = 0; i < (int)col.size(); i++)
            if (col[i].size())
                sq.emplace(col[i].size(), i);
        for (int j = 0; j < (int)row.size(); j++)
            if (row[j].size())
                sq.emplace(row[j].size(), -j - 1);
        int rank = 0;
        while (!sq.empty()) {
            if (width && total > 3500000)
                throw runtime_error("triangular fill limit");
            if (!width && ((total > 750000 && sq.begin()->first >= 18 && rank % 100 == 0) ||
                           (total > 4000000LL && rank % 100 == 0))) {
                int d = dense();
                if (d >= 0)
                    return rank + d;
            }
            int a = -1, b = -1;
            long long best = 10000000000000LL;
            int count = 0;
            for (auto [d, id] : sq) {
                if (++count > 15 || (d == 1 && a != -1))
                    break;
                if (id >= 0) {
                    for (auto [j, x] : col[id]) {
                        long long score = (long long)(d - 1) * (row[j].size() - 1);
                        if (score < best) {
                            best = score;
                            a = id;
                            b = j;
                            if (!score)
                                break;
                        }
                    }
                } else {
                    for (auto [i, x] : row[-id - 1]) {
                        long long score = (long long)(d - 1) * (col[i].size() - 1);
                        if (score < best) {
                            best = score;
                            a = i;
                            b = -id - 1;
                            if (!score)
                                break;
                        }
                    }
                }
                if (!best)
                    break;
            }
            rank++;
            for (auto [i, x] : row[b])
                sq.erase({(int)col[i].size(), i});
            for (auto [j, x] : col[a])
                sq.erase({(int)row[j].size(), -j - 1});
            int invp = inv[col[a].at(b)];
            if (width) {
                history.push_back({a, Vec(row[b].begin(), row[b].end())});
                pr.push_back(b);
                for (auto [i, v] : col[a])
                    if (i != b) {
                        int s = (P - v) * invp % P;
                        auto *__restrict dest = rhs + i * width;
                        const auto *__restrict src = rhs + b * width;
                        for (int j = 0; j < width; j++)
                            dest[j] = (dest[j] + s * src[j]) % P;
                    }
            }
            for (auto [i, u] : row[b])
                if (i != a) {
                    int s = (P - u) * invp % P;
                    for (auto [j, v] : col[a])
                        if (j != b) {
                            auto it = col[i].find(j);
                            if (it == col[i].end()) {
                                int w = s * v % P;
                                col[i].emplace(j, w);
                                row[j].emplace(i, w);
                                total++;
                            } else {
                                int w = (s * v + it->second) % P;
                                if (w) {
                                    it->second = w;
                                    row[j].at(i) = w;
                                } else {
                                    col[i].erase(it);
                                    row[j].erase(i);
                                    total--;
                                }
                            }
                        }
                }
            for (auto [i, x] : row[b])
                if (i != a) {
                    col[i].erase(b);
                    total--;
                    if (col[i].size())
                        sq.emplace(col[i].size(), i);
                }
            for (auto [j, x] : col[a])
                if (j != b) {
                    row[j].erase(a);
                    total--;
                    if (row[j].size())
                        sq.emplace(row[j].size(), -j - 1);
                }
            row[b].clear();
            col[a].clear();
            total--;
        }
        assert(!total);
        return rank;
    }
};
// Count brackets on exterior vectors followed by symmetric forms. At
// h >= 0, byte 15 stores t+100 and the S action has coefficient one.
int ce_rank(const Words &src, const Words &dst, int k, int m, int h = -1,
            vector<Vec> *matrix = nullptr) {
    if (matrix)
        matrix->resize(src.size());
    if (src.empty() || dst.empty())
        return 0;
    unordered_map<Word, int, Hash> idx;
    for (unsigned i = 0; i < dst.size(); i++)
        idx[dst[i]] = i;
    // Use ordinary column echelon form on the smaller positive-only blocks.
    vector<Vec> piv(h < 0 ? dst.size() : 0);
    Elim solver(h < 0 ? 0 : src.size(), h < 0 ? 0 : dst.size());
    int r = 0;
    Vec v, tmp;
    for (const auto &w : src) {
        v.clear();
        if (h >= 0 && k && w.w[0] == 0 && w.w[15] < 100 + h) {
            Word q;
            for (int j = 1; j < k + m; j++)
                q.w[j - 1] = w.w[j];
            q.w[15] = w.w[15] + 1;
            assert(idx.count(q));
            v.emplace_back(idx.at(q), 1);
        }
        for (int i = 0; i < k; i++)
            for (int j = i + 1; j < k + m; j++) {
                auto [c, g] = table[w.w[i]][w.w[j]];
                if (!c)
                    continue;
                int sign = j < k ? (i + j + 1) % 2 : i % 2;
                Word z;
                z.w[15] = w.w[15];
                int a = 0;
                bool ins = false, dup = false;
                for (int h = 0; h < k + m; h++)
                    if (h != i && h != j) {
                        if (w.w[h] == g && j < k) {
                            dup = true;
                            break;
                        }
                        if (!ins && w.w[h] > g) {
                            if (j < k)
                                sign ^= a % 2;
                            z.w[a++] = g;
                            ins = true;
                        }
                        z.w[a++] = w.w[h];
                    }
                if (dup)
                    continue;
                if (!ins) {
                    if (j < k)
                        sign ^= a % 2;
                    z.w[a++] = g;
                }
                assert(a == k + m - 1);
                auto it = idx.find(z);
                assert(it != idx.end());
                v.emplace_back(it->second, sign ? P - c : c);
            }
        canonical(v);
        if (h >= 0) {
            assert(matrix);
            (*matrix)[r] = v;
            solver.add(r++, v);
            continue;
        }
        while (!v.empty()) {
            auto &row = piv[v[0].first];
            if (row.empty()) {
                int t = inv[v[0].second];
                for (auto &z : v)
                    z.second = z.second * t % P;
                row = v;
                r++;
                break;
            }
            reduce(v, row, tmp);
        }
    }
    return h < 0 ? r : solver.solve();
}
void load_jets() {
    ifstream in("jets.txt");
    in >> n;
    assert(n <= 256);
    for (int i = 0; i < n; i++) {
        auto &g = jets[i];
        in >> g.e >> g.x >> g.z >> g.odd >> g.m >> g.g >> g.p >> g.q;
    }
    int K;
    in >> K;
    while (K--) {
        int i, j, x, y;
        in >> i >> j >> x >> y;
        table[i][j] = {x, y};
    }
    for (int i = 1; i < P; i++)
        for (int j = 1; j < P; j++)
            if (i * j % P == 1)
                inv[i] = j;
}
#ifndef MIXED_LIBRARY
int main(int argc, char **argv) {
    assert(argc == 2);
    load_jets();
    ifstream file("blocks");
    if (string(argv[1]) == "positive") {
        // Cache adjacent ranks shared by consecutive positive blocks.
        int e, k, m, x, z;

        while (file >> e >> k >> m >> x >> z) {
            want[key1(e, k, m, x, z)] = true;
            if (k)
                want.emplace(key1(e + 1, k - 1, m, x, z), false);
            want.emplace(key1(e - 1, k + 1, m, x, z), false);
        }
        Word w;
        gen(w, 2, 0, 0, 0, 0, 0, 0);
        sort(solve.begin(), solve.end());
        unordered_map<size_t, int> ranks;

        for (auto [a, b, c, d, f, g] : solve) {
            auto key = [&](int j) { return key2(a - j, b + j, c, d, f, g); };
            auto part = [&](int j) {
                if (b + j < 1)
                    return 0;
                if (!ranks.count(key(j))) {
                    auto &src = blocks[key(j)];
                    auto &dst = blocks[key(j - 1)];
                    ranks[key(j)] = ce_rank(src, dst, b + j, c);
                }
                return ranks[key(j)];
            };
            int size = blocks[key(0)].size(), r0 = part(0), r1 = part(1);

            assert(r0 + r1 <= size);
            cout << a << " " << b << " " << c << " " << d << " " << f << " " << g << " " << size
                 << " " << r0 << " " << r1 << '\n';
        }
        return 0;
    }
    assert(string(argv[1]) == "joint");
    vector<array<int, 8>> cases;
    int g, mid, lo, h, K, m, N, prev;
    while (file >> g >> mid >> lo >> h >> K >> m >> N >> prev) {
        cases.push_back({g, mid, lo, h, K, m, N, prev});
        for (int dr = -1; dr <= 1; dr++)
            for (int t = lo; t <= h; t++)
                for (int j = 0; j < 4; j++) {
                    int a = j & 1, b = j >> 1;
                    int e = 16 + g - dr + a + b, k = K + dr - a - b, x = 10 - 2 * t - 2 * a + 2 * b,
                        z = 5 - mid + 3 * t + 3 * a - 2 * b;
                    if (k >= 0)
                        want.emplace(key1(e, k, m, x, z), false);
                }
    }
    Word init;
    gen(init, 2, 0, 0, 0, 0, 0, 0);
    sort(cases.begin(), cases.end(), [](auto &x, auto &y) { return x[6] < y[6]; });

    for (auto [g, mid, lo, h, K, m, N, prev] : cases) {
        // The three degrees use dr=-1,0,1. The flags mark S and V1.
        Words B[3];
        for (int dr = -1; dr <= 1; dr++)
            for (int t = lo; t <= h; t++)
                for (int j = 0; j < 4; j++) {
                    int a = j & 1, b = j >> 1;
                    int e = 16 + g - dr + a + b, k = K + dr - a - b, x = 10 - 2 * t - 2 * a + 2 * b,
                        z = 5 - mid + 3 * t + 3 * a - 2 * b;
                    if (k < 0)
                        continue;
                    auto it = blocks.find(key2(e, k, m, x, z, x + z - (e + k) / 2));
                    if (it == blocks.end())
                        continue;
                    for (auto &w : it->second) {
                        Word u;
                        int p = 0;
                        if (a)
                            u.w[p++] = 0;
                        if (b)
                            u.w[p++] = 1;
                        for (int i = 0; i < k + m; i++)
                            u.w[p++] = w.w[i];
                        assert(p <= 15);
                        u.w[15] = 100 + t;
                        B[dr + 1].push_back(u);
                    }
                }
        assert(B[1].size() == N);
        vector<Vec> out, in;
        int x = ce_rank(B[1], B[0], K, m, h, &out);
        int y = ce_rank(B[2], B[1], K + 1, m, h, &in);
        vector<int> sums(B[0].size()), seen;
        for (const Vec &v : in) {
            seen.clear();
            for (auto [i, a] : v)
                for (auto [j, b] : out[i]) {
                    sums[j] = (sums[j] + a * b) % P;
                    seen.push_back(j);
                }
            for (int j : seen)
                assert(!sums[j]);
        }
        assert(x + y <= N && x + y >= N - prev);

        cout << g << " " << mid << " " << lo << " " << h << " " << K << " " << m << " " << N << " "
             << prev << " " << x << " " << y << " " << N - x - y << endl;
    }
}
#endif

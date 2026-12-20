#pragma once

#include <gmpxx.h>
#include <sys/resource.h>

#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <map>
#include <memory>
#include <numeric>
#include <set>
#include <stdexcept>
#include <string>
#include <tuple>
#include <unordered_map>
#include <utility>
#include <vector>

using namespace std;
using Q = mpq_class;
using Sparse = map<int, Q>;
using Matrix = vector<Sparse>; // columns

inline void memory_check() {
    rusage usage{};
    if (getrusage(RUSAGE_SELF, &usage) != 0)
        throw runtime_error("getrusage");
    auto bytes = usage.ru_maxrss;
#ifndef __APPLE__
    bytes *= 1024;
#endif
    if (bytes > 790000000)
        throw runtime_error("memory guard");
}

inline void add(Sparse &out, int i, const Q &value) {
    if (value == 0)
        return;
    auto [it, fresh] = out.try_emplace(i, value);
    if (!fresh) {
        it->second += value;
        if (it->second == 0)
            out.erase(it);
    }
}

inline void sparse_add(Sparse &out, const Sparse &in, const Q &weight) {
    if (weight == 0)
        return;
    for (auto &[i, v] : in)
        add(out, i, weight * v);
}

struct Pivot {
    int row, col;
    Sparse tail;  // normalized image without pivot coordinate
    Sparse other; // normalized change of source coordinates at this step
};

struct Factor {
    vector<Pivot> steps;
    vector<int> free_cols;

    // Use the shortest available row and then the shortest incident column.
    // A previous image is quotiented by omitting its pivot rows as coordinates.
    void eliminate(Matrix columns, int rows, const vector<int> &domain, bool project) {
        assert(steps.empty() && free_cols.empty());
        vector<set<int>> incident(rows);
        vector<bool> available(columns.size());
        for (int j : domain) {
            available[j] = true;
            for (auto &[i, v] : columns[j])
                incident[i].insert(j);
        }
        set<pair<int, int>> queue;
        for (int i = 0; i < rows; ++i)
            if (!incident[i].empty())
                queue.emplace(int(incident[i].size()), i);
        while (!queue.empty()) {
            if (steps.size() % 128 == 0)
                memory_check();
            int i = queue.begin()->second;
            int j = *incident[i].begin();
            for (int k : incident[i])
                if (columns[k].size() < columns[j].size())
                    j = k;
            available[j] = false;
            Sparse col = std::move(columns[j]);
            Q denom = col.at(i);
            col.erase(i);
            for (auto &[r, v] : col)
                v /= denom;
            queue.erase(queue.begin());
            for (auto &[r, v] : col) {
                queue.erase({int(incident[r].size()), r});
                incident[r].erase(j);
            }
            Sparse others;
            for (int k : incident[i])
                if (k != j) {
                    auto &ck = columns[k];
                    Q w = ck.at(i);
                    ck.erase(i);
                    others[k] = w / denom;
                    for (auto &[r, v] : col) {
                        auto [it, fresh] = ck.try_emplace(r, 0);
                        it->second -= w * v;
                        if (fresh)
                            incident[r].insert(k);
                        else if (!it->second) {
                            incident[r].erase(k);
                            ck.erase(it);
                        }
                    }
                }
            incident[i].clear();
            for (auto &[r, v] : col)
                if (!incident[r].empty())
                    queue.emplace(int(incident[r].size()), r);
            if (!project)
                col.clear();
            steps.push_back({i, j, std::move(col), std::move(others)});
        }
        for (int j : domain)
            if (available[j]) {
                assert(columns[j].empty());
                free_cols.push_back(j);
            }
    }

    Matrix kernel() {
        Matrix result;
        for (int j : free_cols) {
            Sparse vec{{j, 1}};
            for (auto s = steps.rbegin(); s != steps.rend(); ++s) {
                Q value = 0;
                for (auto &[k, v] : s->other) {
                    auto it = vec.find(k);
                    if (it != vec.end())
                        value -= v * it->second;
                }
                if (value != 0)
                    vec.emplace(s->col, value);
            }
            result.push_back(std::move(vec));
        }
        for (auto &s : steps)
            s.other.clear();
        return result;
    }

    void reduce(Sparse &vec) const {
        for (auto &s : steps) {
            auto p = vec.find(s.row);
            if (p == vec.end())
                continue;
            Q w = -p->second;
            vec.erase(p);
            sparse_add(vec, s.tail, w);
        }
    }

    vector<int> complement(int n) const {
        vector<bool> used(n);
        for (auto &s : steps)
            used[s.row] = true;
        vector<int> result;
        for (int i = 0; i < n; ++i)
            if (!used[i])
                result.push_back(i);
        return result;
    }
};

inline vector<int> all(int n) {
    vector<int> ids(n);
    iota(ids.begin(), ids.end(), 0);
    return ids;
}

constexpr int MAX = 14;
using Word = array<uint16_t, MAX>;

struct Hash {
    size_t operator()(const Word &x) const {
        size_t h = 0;
        for (auto i : x)
            h = h * 1000003u + i;
        return h;
    }
};

using Weight = pair<int, int>;
using Signature = vector<int>; // one entry per species, negative for ghosts

// Coordinate functions of traceless matrices in E_ij, H_i=E_ii-E_(i+1,i+1).
struct Gauge {
    int N, d;
    int M[8][3][3]{};
    int f[8][8][8]{}; // [i,j]^k
    int inv[8][8]{};  // (2N) times the inverse of -2 Tr
    vector<int> raising;
    vector<Weight> weight;
    struct Colour {
        int c, d, mult;
    };
    vector<Colour> chain[8][8];

    explicit Gauge(int rank) : N(rank), d(N * N - 1) {
        assert(N == 2 || N == 3);
        int id[3][3]{};
        int l = 0;
        for (int i = 0; i < N; ++i)
            for (int j = 0; j < N; ++j)
                if (i != j) {
                    id[i][j] = l;
                    M[l][i][j] = 1;
                    if (j == i + 1)
                        raising.push_back(l);
                    weight.emplace_back((i == 0) - (j == 0), (j == 2) - (i == 2));
                    ++l;
                }
        for (int i = 0; i < N; ++i)
            for (int j = 0; j < N; ++j)
                if (i != j)
                    inv[id[i][j]][id[j][i]] = -N;
        const int h = l;
        for (int i = 1; i < N; ++i) {
            M[l][i - 1][i - 1] = 1;
            M[l][i][i] = -1;
            weight.emplace_back(0, 0);
            for (int j = 1; j < N; ++j)
                inv[l][h + j - 1] = -min(i, j) * (N - max(i, j));
            ++l;
        }
        for (int a = 0; a < d; ++a)
            for (int b = 0; b < d; ++b) {
                int diagonal = 0;
                for (int i = 0; i < N; ++i)
                    for (int j = 0; j < N; ++j) {
                        int v = 0;
                        for (int k = 0; k < N; ++k)
                            v += M[a][i][k] * M[b][k][j] - M[b][i][k] * M[a][k][j];
                        if (i != j)
                            f[a][b][id[i][j]] = v;
                        else {
                            diagonal += v;
                            if (i < N - 1)
                                f[a][b][h + i] = diagonal;
                        }
                    }
                assert(!diagonal);
            }
        for (int a = 0; a < d; ++a)
            for (int b = 0; b < d; ++b)
                for (int c = 0; c < d; ++c)
                    for (int e = 0; e < d; ++e) {
                        int k = 0;
                        for (int r = 0; r < d; ++r)
                            for (int s = 0; s < d; ++s)
                                k += f[e][r][a] * inv[r][s] * f[c][s][b];
                        if (k)
                            chain[a][b].push_back({c, e, k});
                    }
    }
};

struct Singlets {
    vector<Word> zero;
    vector<int> free;
    Matrix basis;
    Signature sig;
    vector<int> low, high, parity;
    map<Weight, int> multiplicity;

    void enumerate(const Gauge &G, int slot, Word &cols, int h, int k) {
        if (slot == int(low.size())) {
            ++multiplicity[{h, k}];
            if (h == 0 && k == 0)
                zero.push_back(cols);
            return;
        }
        int start = slot == low[slot] ? 0 : cols[slot - 1] + parity[slot];
        int stop = G.d - parity[slot] * (high[slot] - slot - 1);
        for (int c = start; c < stop; ++c) {
            cols[slot] = c;
            enumerate(G, slot + 1, cols, h + G.weight[c].first, k + G.weight[c].second);
        }
    }

    Singlets(const Gauge &G, const Signature &signs) : sig(signs) {
        for (int s : sig) {
            int begin = low.size();
            for (int j = 0; j < abs(s); ++j) {
                low.push_back(begin);
                high.push_back(begin + abs(s));
                parity.push_back(s < 0);
            }
        }
        Word cols{};
        enumerate(G, 0, cols, 0, 0);
        int expected = multiplicity[{0, 0}] - multiplicity[{1, 0}];
        if (G.N == 3)
            expected += -multiplicity[{0, 1}] + multiplicity[{2, 1}] + multiplicity[{1, 2}] -
                        multiplicity[{2, 2}];
        assert(expected >= 0);
        if (!expected)
            return;
        Matrix values(zero.size());
        unordered_map<Word, int, Hash> row;
        for (int j = 0; j < int(zero.size()); ++j) {
            for (int r : G.raising)
                for (int k = 0; k < int(low.size()); ++k)
                    for (int c = 0; c < G.d; ++c) {
                        int v = G.f[r][c][zero[j][k]];
                        if (!v)
                            continue;
                        Word w = zero[j];
                        int pos = k;
                        w[pos] = c;
                        while (pos > low[k] && w[pos - 1] > c) {
                            swap(w[pos], w[pos - 1]);
                            --pos;
                        }
                        while (pos + 1 < high[k] && w[pos + 1] < c) {
                            swap(w[pos], w[pos + 1]);
                            ++pos;
                        }
                        if (parity[k]) {
                            if ((pos > low[k] && w[pos - 1] == c) ||
                                (pos + 1 < high[k] && w[pos + 1] == c))
                                continue;
                            if (abs(pos - k) % 2)
                                v = -v;
                        }
                        // Distinct simple roots produce distinct output weights.
                        int idx = row.try_emplace(w, int(row.size())).first->second;
                        add(values[j], idx, Q(v));
                    }
        }
        Factor fac;
        fac.eliminate(std::move(values), row.size(), all(zero.size()), false);
        assert(int(fac.free_cols.size()) == expected);
        basis = fac.kernel();
        free = std::move(fac.free_cols);
    }
};

#pragma once
#include "exact.hpp"

struct Jet {
    int b, x, y;
};

struct Entry {
    Word species;
    const Singlets *singlet;
    int local;
};

struct Space {
    vector<Entry> basis;
    unordered_map<Word, int, Hash> tests;
    int size() const { return int(basis.size()); }

    void insert(const Word &letters, const Singlets &s, int degree) {
        for (int j = 0; j < int(s.free.size()); ++j) {
            Word key = letters;
            for (int k = 0; k < degree; ++k)
                key[k] += s.zero[s.free[j]][k];
            bool fresh = tests.emplace(key, size()).second;
            assert(fresh);
            basis.push_back({letters, &s, j});
        }
    }

    template <class Emit> void expand(int id, Emit emit) const {
        auto &[base, s, j] = basis[id];
        for (auto &[k, v] : s->basis[j]) {
            auto &cols = s->zero[k];
            Word w = base;
            for (int i = 0; i < int(s->low.size()); ++i)
                w[i] += cols[i];
            emit(w, v);
        }
    }
};

using Grade = pair<int, int>; // (number of b, ghost degree)
using Spaces = map<Grade, Space>;
using Polynomial = unordered_map<Word, Q, Hash>;

struct Theory {
    Gauge G;
    int bound;
    vector<Jet> species;
    int number[2][MAX + 1][MAX + 1]{};
    int ghost;
    map<Signature, Singlets> cache;
    long fact[MAX + 1]{1};

    int code(int b, int dx, int dy) const {
        assert(dx >= 0 && dy >= 0 && 2 * b + dx + dy <= bound && (dx + dy || b));
        return number[b][dx][dy];
    }

    static int colour(int id) { return id % 8; }
    int choose(int n, int k) const { return int(fact[n] / fact[k] / fact[n - k]); }

    explicit Theory(int rank) : G(rank), bound(rank == 2 ? 14 : 8) {
        for (int i = 1; i <= bound; ++i)
            fact[i] = fact[i - 1] * i;
        for (int b = 1; b >= 0; --b) {
            if (!b)
                ghost = 8 * species.size();
            for (int w = b ? 0 : 1; w <= bound - 2 * b; ++w)
                for (int x = 0; x <= w; ++x) {
                    number[b][x][w - x] = 8 * species.size();
                    species.push_back({b, x, w - x});
                }
        }
        setup_tree();
    }

    void enumerate(Spaces &spaces, Word &letters, Signature &sig, int x, int y, int start = 0,
                   int bcount = 0, int gcount = 0) {
        if (!x && !y) {
            auto &s = cache.try_emplace(sig, G, sig).first->second;
            if (!s.free.empty())
                spaces[{bcount, gcount}].insert(letters, s, bcount + gcount);
            return;
        }
        for (int t = start; t < int(species.size()); ++t) {
            auto [b, a, c] = species[t];
            a += b;
            c += b;
            if (a > x || c > y)
                continue;
            int k0 = bcount + gcount;
            for (int k = 1; k * a <= x && k * c <= y && (b || k <= G.d); ++k) {
                letters[k0 + k - 1] = 8 * t;
                sig.push_back(b ? k : -k);
                enumerate(spaces, letters, sig, x - k * a, y - k * c, t + 1, bcount + b * k,
                          gcount + (1 - b) * k);
                sig.pop_back();
            }
            fill(letters.begin() + k0, letters.end(), 0);
        }
    }

    // Merge two ordered output letters (a,b) placed at the front with the
    // unaffected sorted tail. Return zero on a repeated exterior generator.
    int target(const Space &to, const Word &w, int length, int skip1, int skip2, int a, int b,
               int &sign) const {
        Word o{};
        int n = 0;
        for (int i = 0; i < length; ++i)
            if (i != skip1 && i != skip2)
                o[n++] = w[i];
        for (int letter : {b, a}) {
            int j = n;
            while (j > 0 && o[j - 1] > letter) {
                o[j] = o[j - 1];
                --j;
            }
            if (letter >= ghost) {
                if (j > 0 && o[j - 1] == letter)
                    return -1;
                // Only odd letters passed from the front count.
                int earlier = j;
                while (earlier > 0 && o[earlier - 1] >= ghost)
                    --earlier;
                if ((j - earlier) % 2)
                    sign = -sign;
            }
            o[j] = letter;
            ++n;
        }
        auto it = to.tests.find(o);
        return it == to.tests.end() ? -1 : it->second;
    }

    struct Split {
        int first, second, coefficient;
    };
    vector<vector<Split>> tree;

    void setup_tree() {
        tree.resize(8 * species.size());
        for (int t = 0; t < int(species.size()); ++t) {
            auto [b, x, y] = species[t];
            for (int i = 0; i <= x; ++i)
                for (int j = 0; j <= y; ++j) {
                    if (!i && !j)
                        continue;
                    if (!b && i == x && j == y)
                        continue;
                    int factor = choose(x, i) * choose(y, j);
                    for (int A = 0; A < G.d; ++A)
                        for (int B = 0; B < G.d; ++B)
                            for (int C = 0; C < G.d; ++C) {
                                int f = G.f[B][C][A];
                                if (!f)
                                    continue;
                                int first = code(0, i, j) + B, second = code(b, x - i, y - j) + C;
                                if (!b && first >= second)
                                    continue; // 1/2 [c,c]
                                tree[8 * t + A].push_back({first, second, f * factor});
                            }
                }
        }
    }

    Sparse tree_column(const Space &from, int index, const Space &to, int m, int g) const {
        Sparse image;
        if (!to.size())
            return image;
        from.expand(index, [&](const Word &w, const Q &v) {
            for (int i = 0; i < m + g; ++i)
                for (auto &t : tree[w[i]]) {
                    int sign = (i >= m && (i - m) % 2) ? -1 : 1;
                    int pos = target(to, w, m + g, i, -1, t.first, t.second, sign);
                    if (pos >= 0)
                        add(image, pos, v * (sign * t.coefficient));
                }
        });
        return image;
    }

    struct PairJet {
        int c, d;
        Q mult;
    };
    map<pair<int, int>, vector<PairJet>> pair_jets;

    // C is at the second vertex, D at the first. Direct integral on
    // 0<v<u<1, weights u and v on the second spoke.
    const vector<PairJet> &fan(int l, int r) {
        auto [found, fresh] = pair_jets.try_emplace({l, r});
        if (!fresh)
            return found->second;
        auto [be, a, b] = species[l];
        auto [bf, c, d] = species[r];
        assert(be);
        int n = a + b, m = c + d;
        map<pair<int, int>, Q> moments;
        for (int i = 0; i <= a; ++i)
            for (int j = 0; j <= b; ++j)
                for (int k = 0; k <= c; ++k)
                    for (int h = 0; h <= d; ++h) {
                        int A = i + j, B = k + h;
                        Q val = 0;
                        for (int s = 0; s <= n - A; ++s) {
                            Q term = Q(2 * choose(n - A, s)) * fact[m + s + 1] * fact[A];
                            term /= fact[m + s + A + 2];
                            term /= m - B + s + 1;
                            if (s % 2)
                                val -= term;
                            else
                                val += term;
                        }
                        moments[{i + k, j + h}] +=
                            val * choose(a, i) * choose(b, j) * choose(c, k) * choose(d, h);
                    }
        Q mass = 0;
        for (auto &[ij, v] : moments) {
            mass += v;
            auto [x, y] = ij;
            for (int mu : {0, 1}) {
                auto weight = mu ? -v : v;
                int first = code(0, x + 1 - mu, y + mu);
                int second = code(bf, a + c - x + mu, b + d - y + 1 - mu);
                found->second.push_back({first, second, weight});
                if (bf) {
                    int altfirst = code(1, x + 1 - mu, y + mu);
                    int altsecond = code(0, a + c - x + mu, b + d - y + 1 - mu);
                    found->second.push_back({altfirst, altsecond, -weight});
                }
            }
        }
        Q expected = 0;
        for (int i = 0; i <= n; ++i) {
            int power = m + i;
            Q summand = Q(choose(n, i)) * (1 << (n - i)) * ((1 << (power + 2)) - 2);
            summand /= (power + 1) * (power + 2);
            if (i % 2)
                expected -= summand;
            else
                expected += summand;
        }
        assert(mass == expected);
        return found->second;
    }

    Sparse loop_column(const Space &from, int index, const Space &to, int m, int g) {
        Sparse image;
        if (!to.size() || !m)
            return image;
        from.expand(index, [&](const Word &w, const Q &v) {
            for (int i = 0; i < m; ++i)
                for (int j = i + 1; j < m + g; ++j) {
                    auto &jets = fan(w[i] / 8, w[j] / 8);
                    for (auto &col : G.chain[colour(w[i])][colour(w[j])])
                        for (auto &t : jets) {
                            int sign = (j >= m && (j - m) % 2) ? -1 : 1;
                            int pos = target(to, w, m + g, i, j, t.c + col.c, t.d + col.d, sign);
                            if (pos >= 0)
                                add(image, pos, v * t.mult * (sign * col.mult));
                        }
                }
        });
        for (auto &[i, v] : image)
            v /= 2 * G.N;
        return image;
    }
};

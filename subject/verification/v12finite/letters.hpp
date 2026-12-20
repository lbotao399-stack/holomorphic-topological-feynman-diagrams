#pragma once
#include "bf.hpp"

// Direct expansion of the fundamental traces used in Table 3.
struct Letters {
    const Theory &bf;
    struct Poly {
        int length{};
        Polynomial values;
        void add(Word w, const Q &v, int threshold) {
            int sign = 1;
            for (int a = 1; a < length; ++a) {
                int pos = a;
                while (pos && w[pos - 1] > w[pos]) {
                    if (w[pos] >= threshold)
                        sign = -sign;
                    swap(w[pos - 1], w[pos]);
                    --pos;
                }
                if (pos && w[pos] >= threshold && w[pos - 1] == w[pos])
                    return;
            }
            auto it = values.try_emplace(w, 0).first;
            it->second += v * sign;
            if (!it->second)
                values.erase(it);
        }
    };

    Poly trace(vector<int> jets) const {
        Poly result{int(jets.size()), {}};
        Word w{};
        auto &G = bf.G;
        auto step = [&](auto &&self, int start, int i, int depth, int mult) -> void {
            if (depth == int(jets.size())) {
                if (start == i)
                    result.add(w, mult, bf.ghost);
                return;
            }
            for (int a = 0; a < G.d; ++a)
                for (int j = 0; j < G.N; ++j)
                    if (G.M[a][i][j]) {
                        w[depth] = jets[depth] + a;
                        self(self, start, j, depth + 1, mult * G.M[a][i][j]);
                    }
        };
        for (int i = 0; i < G.N; ++i)
            step(step, i, i, 0, 1);
        return result;
    }

    Poly B(int n) const {
        vector<int> word(n, bf.code(1, 0, 0));
        word.push_back(bf.code(0, 0, 1));
        return trace(word);
    }

    Poly C(int n) const {
        vector<int> word(n, bf.code(1, 0, 0));
        word.push_back(bf.code(0, 1, 0));
        word.push_back(bf.code(0, 0, 1));
        auto result = trace(word);
        swap(word[n], word[n + 1]);
        for (auto &[w, v] : trace(word).values)
            result.add(w, -v, bf.ghost);
        return result;
    }

    Poly multiply(const Poly &p, const Poly &q) const {
        Poly result{p.length + q.length, {}};
        for (auto &[w, x] : p.values)
            for (auto &[u, y] : q.values) {
                Word key = w;
                copy_n(u.begin(), q.length, key.begin() + p.length);
                result.add(key, x * y, bf.ghost);
            }
        return result;
    }

    Poly derivative(const Poly &p, int dir) const {
        Poly result{p.length, {}};
        for (auto &[w, x] : p.values)
            for (int i = 0; i < p.length; ++i) {
                Word key = w;
                auto [b, a, c] = bf.species[w[i] / 8];
                key[i] = bf.code(b, a + (dir == 1), c + (dir == 2)) + Theory::colour(w[i]);
                result.add(key, x, bf.ghost);
            }
        return result;
    }

    Poly printed(int x, int y, int m, int g) const {
        if (x != y)
            return {};
        if (g == 2 && x == m + 1 && ((bf.G.N == 2 && m % 2 == 0) || (bf.G.N == 3 && x <= 2)))
            return C(m);
        if (bf.G.N == 3 && x == 2 && m == 0 && g == 4)
            return multiply(C(0), C(0));
        if (bf.G.N != 2)
            return {};
        if (g == 5 && (m == 1 || m == 3) && x == m + 4)
            return multiply(multiply(B(m), derivative(C(0), 2)), derivative(derivative(C(0), 1), 1));
        if (g == 4 && x == 6 && m == 2)
            return multiply(multiply(B(1), derivative(derivative(B(1), 2), 1)),
                            derivative(derivative(C(0), 1), 1));
        return {};
    }

    Sparse coordinates(Poly poly, const Space &space) const {
        Sparse result;
        for (auto &[w, v] : poly.values) {
            auto id = space.tests.find(w);
            if (id != space.tests.end())
                result[id->second] = v;
        }
        for (auto &[j, x] : result)
            space.expand(j, [&](const Word &w, const Q &v) { poly.add(w, -v * x, bf.ghost); });
        if (!poly.values.empty())
            throw runtime_error("trace is not an invariant");
        return result;
    }
};

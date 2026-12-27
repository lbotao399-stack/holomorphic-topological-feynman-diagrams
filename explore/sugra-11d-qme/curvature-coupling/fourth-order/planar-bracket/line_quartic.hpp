// Second ordered recursion using 6 t_{3,1} = [t_{3,0}, t_{1,2}].
// Included in line_six.cpp for the independent choice of defining bracket.
struct Term {
    Word w;
    int len, power;
    Q value;
};
using Terms = std::vector<Term>;
using Raw = std::array<std::array<Map, max_power + 1>, max_length + 1>;
Terms cubic30[2 * top][2 * top], cubic12[2 * top][2 * top], quartic31[2 * top][2 * top];

// The two cubic adjoint actions follow by rotating the defining seed.
// Suppress only nonsingleton words containing the central generator.
void primitive(Terms &target, int r, int s, bool mixed) {
    int linear = mixed ? s - 2 * r : 3 * s;
    if (linear) {
        Letter a = mixed ? mode(r, s + 1) : mode(r + 2, s - 1);
        target.push_back({Word{a}, 1, 0, Q(linear)});
    }
    int p = r - (mixed ? 2 : 0), q = s - (mixed ? 1 : 3);
    if (p < 0 || q < 0) return;
    Q scalar = mixed ? fraction(r * (r - 1) * s, 4)
                     : fraction(s * (s - 1) * (s - 2), 4);
    target.push_back({Word{mode(p, q)}, 1, 1, scalar});
    for (int a = 0; a <= p; ++a) {
        for (int b = 0; b <= q; ++b) {
            int c = p - a, f = q - b;
            if (a + b == 0 || c + f == 0) continue;
            long v = 3L * (a + b + 1) * choose(a + b, a)
                     * (c + f + 1) * choose(c + f, c);
            Q coef = fraction(v, 2 * choose(r + s, r));
            target.push_back({Word{mode(a, b), mode(c, f)}, 2, 0, coef});
        }
    }
}

void insert(Raw &out, const Word &u, int l, int j, const Q &c, int h, const Terms &op) {
    for (const auto &a : op) {
        int len = l - 1 + a.len, power = j + a.power;
        if (3 * (len - 1) + 2 * power > top - 1) continue;
        if (len > 1 && !a.w[0]) continue;
        Word w{};
        for (int i = 0; i < h; ++i) w[i] = u[i];
        for (int i = 0; i < a.len; ++i) w[h + i] = a.w[i];
        for (int i = h + 1; i < l; ++i) w[i + a.len - 1] = u[i];
        out[len][power][w] += c * a.value;
    }
}

const Terms &quartic(int r, int s) {
    auto &res = quartic31[r][s];
    if (!res.empty()) return res;
    Raw out;
    for (const auto &a : cubic12[r][s])
        for (int i = 0; i < a.len; ++i)
            insert(out, a.w, a.len, a.power, a.value / 6, i, cubic30[x(a.w[i])][y(a.w[i])]);
    for (const auto &a : cubic30[r][s])
        for (int i = 0; i < a.len; ++i)
            insert(out, a.w, a.len, a.power, -a.value / 6, i, cubic12[x(a.w[i])][y(a.w[i])]);
    for (int l = 1; l <= 3; ++l)
        for (int j = 0; j <= 2; ++j)
            for (auto &[w, c] : out[l][j])
                if (c != 0) res.push_back({w, l, j, c});
    return res;
}

// Insert [t_{m-2,0},-] in each pure y slot of [t_{3,1},t_{0,n}].
// A quarter turn and antisymmetry give a representative with axes
// exchanged if the first degree exceeds the second.
void pure_slots(Raw &out, int m, const Term &v) {
    assert(v.len <= 2);
    for (int slot = 0; slot < v.len; ++slot) {
        assert(x(v.w[slot]) == 0);
        int p = m - 2, q = y(v.w[slot]);
        if (!q) continue;
        bool flip = p > q;
        if (flip) std::swap(p, q);
        for (int l = 1; 3 * (l + v.len - 2) <= top - 1; ++l) {
            for (int j = 0; 3 * (l + v.len - 2) + 2 * (j + v.power) <= top - 1; ++j) {
                for (const auto &[w, c] : W[p][q][l][j]) {
                    if (!w[0] && v.len > 1) continue;
                    Word u{};
                    for (int i = 0; i < l; ++i)
                        u[i + slot] = flip ? mode(y(w[i]), x(w[i])) : w[i];
                    if (v.len == 2) u[slot ? 0 : l] = v.w[1 - slot];
                    out[l + v.len - 1][j + v.power][u] += v.value * c;
                }
            }
        }
    }
}

void expand_quartic(int m, int n) {
    Raw out;
    for (const auto &v : quartic(0, n)) {
        if (v.len == 1 && v.power == 0) {
            assert(v.w[0] == mode(2, n) && v.value == 3 * n);
            continue;
        }
        pure_slots(out, m, v);
    }
    Q weight = fraction(3 * n, (n + 1) * (n + 2));
    for (int l = 1; l <= max_length; ++l) {
        for (int j = 0; 3 * (l - 1) + 2 * j <= top - 1; ++j) {
            // The remaining slot 3n t_{2,n} needs the raising action twice.
            for (const auto &[w, c] : W[m - 2][n + 2][l][j]) {
                for (int i = 0; i < l; ++i) {
                    if (!y(w[i])) continue;
                    Word u = w;
                    u[i] += X - Y;
                    Q first = weight * y(w[i]) * c;
                    for (int h = 0; h < l; ++h) {
                        if (!y(u[h])) continue;
                        Word z = u;
                        z[h] += X - Y;
                        out[l][j][z] += first * y(u[h]);
                    }
                }
            }
            for (const auto &[w, c] : W[m - 2][n][l][j])
                for (int i = 0; i < l; ++i)
                    insert(out, w, l, j, -c, i, quartic(x(w[i]), y(w[i])));
        }
    }
    Q norm = fraction(1, m - 2);
    for (int l = 1; l <= max_length; ++l) {
        for (int j = 0; 3 * (l - 1) + 2 * j <= top - 1; ++j) {
            auto &v = W[m][n][l][j];
            v.reserve(out[l][j].size());
            for (auto &[w, c] : out[l][j]) {
                if (!c) continue;
                int p = 0, q = 0;
                for (int k = 0; k < l; ++k) {
                    assert(w[k] || l == 1);
                    p += x(w[k]);
                    q += y(w[k]);
                }
                assert(p == m + 1 - 2 * (l + j) && q == n + 1 - 2 * (l + j));
                c *= norm;
                v.emplace_back(w, std::move(c));
            }
            Map().swap(out[l][j]);
        }
    }
}

bool needed[top + 1][2 * top];
void need(int m, int n) {
    if (m > n) std::swap(m, n);
    if (m <= 2 || needed[m][n]) return;
    needed[m][n] = true;
    need(m - 2, n + 2);
    need(m - 2, n);
    for (int j = 1; j <= n - 2; ++j) need(m - 2, j);
}

void build_quartic() {
    for (int m = 1; m <= top - 3; ++m)
        for (int n = m; n <= top - 3; ++n) need(m, n);
    for (int m = 1; m <= top; m += 2) need(m, m);
    for (int r = 0; r <= 2 * top - 2; ++r) {
        for (int s = 0; s + r <= 2 * top - 2; ++s) {
            primitive(cubic30[r][s], r, s, false);
            primitive(cubic12[r][s], r, s, true);
        }
    }
    for (int n = 1; n < 2 * top; ++n)
        W[1][n][1][0].push_back({Word{mode(0, n - 1)}, Q(n)});
    for (int n = 2; n < 2 * top - 1; ++n)
        W[2][n][1][0].push_back({Word{mode(1, n - 1)}, Q(2 * n)});
    int checks = 0;
    for (int m = 3; m <= top; ++m) {
        for (int n = m; n <= 2 * top - m; ++n) {
            if (!needed[m][n]) continue;
            expand_quartic(m, n);
            for (int j = 0; 2 * j < m; ++j) {
                const auto &v = W[m][n][1][j];
                assert(v.size() == 1 && v[0].second == moyal(m, n, j));
                ++checks;
            }
        }
        // A later pure y slot can still use W[j][top-2] after an axis exchange.
        for (int n = top - 1; n < 2 * top; ++n)
            for (auto &row : W[m - 2][n])
                for (auto &poly : row) Polynomial().swap(poly);
    }
    std::cout << "Moyal checks " << checks << '\n';
}

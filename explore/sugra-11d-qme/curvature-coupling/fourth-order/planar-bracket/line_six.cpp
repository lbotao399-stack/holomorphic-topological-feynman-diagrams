// Symmetric linear projection of [t_{m,0},t_{0,n}] through area power 19.
// Use ordered words for the defining relations. Project their adjacent
// differences on spectator slots recursively. Every coefficient is rational.

#ifdef NDEBUG
#error "Keep assertions on for the projection checks."
#endif

#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstring>
#include <iostream>
#include <limits>
#include <numeric>
#include <string_view>
#include <unordered_map>
#include <utility>
#include <vector>
#include <gmpxx.h>

namespace {
using Q = mpq_class;
using Letter = std::uint16_t;
using Word = std::array<Letter, 8>;
using Polynomial = std::vector<std::pair<Word, Q>>;

static_assert(std::numeric_limits<long>::digits >= 62);
constexpr int top = 19;
constexpr int X = 256, Y = 1;
constexpr int max_depth = (top - 1) / 3;
constexpr int max_length = max_depth + 1;
constexpr int max_power = (top - 1) / 2;

Letter mode(int p, int q) {
    assert(0 <= p && p < 2 * top && 0 <= q && q < 2 * top);
    return (p << 8) + q;
}
int x(Letter t) { return t >> 8; }
int y(Letter t) { return t & 255; }
int degree(Letter t) { return x(t) + y(t); }

struct Hash {
    std::size_t operator()(const Word &w) const noexcept {
        std::uint64_t a, b;
        std::memcpy(&a, w.data(), 8);
        std::memcpy(&b, w.data() + 4, 8);
        a *= 0x9e3779b97f4a7c15ULL;
        a ^= a >> 31;
        a += b;
        a *= 0x94d049bb133111ebULL;
        return a ^ (a >> 32);
    }
};
using Map = std::unordered_map<Word, Q, Hash>;

Q fraction(long a, long b = 1) {
    assert(b > 0);
    long g = std::gcd(a, b);
    return Q(a / g, b / g);
}

long choose(int n, int k) {
    if (k < 0 || k > n) return 0;
    long a = 1;
    for (int i = 1; i <= k; ++i) a = a * (n + 1 - i) / i;
    return a;
}

struct Split {
    Letter a, b;
    Q value;
};
std::vector<Split> splits[2 * top][2 * top];

// Positive weights in -[t_{2,1},t_{r,s}]. A word of length >1
// containing t_{0,0} can never give a single central letter.
void split_weights() {
    for (int r = 1; r < top; ++r) {
        for (int s = 2; r + s <= 2 * top; ++s) {
            for (int a = 0; a < r; ++a) {
                for (int b = 0; b < s - 1; ++b) {
                    int c = r - 1 - a, f = s - 2 - b;
                    if (a + b == 0 || c + f == 0) continue;
                    long v = 3L * (a + b + 1) * choose(a + b, a)
                             * (c + f + 1) * choose(c + f, c);
                    splits[r][s].push_back(
                        {mode(a, b), mode(c, f), fraction(v, 2 * choose(r + s, r))});
                }
            }
        }
    }
}

// W[m][n][l][j] is at sigma_2^j sigma_3^(l-1), in this particular
// ordered recursion. Only m <= n is required.
Polynomial W[top + 1][2 * top][max_length + 1][max_power + 1];

void expand(int m, int n, int l, int j) {
    auto &result = W[m][n][l][j];
    if (2 * (l + j) > m + 1) return;
    auto &same = W[m - 1][n][l][j];
    auto &raised = W[m - 1][n + 1][l][j];
    auto &split = W[m - 1][n][l - 1][j];
    Map out;
    out.reserve(same.size() + split.size() + raised.size());
    Q scale = fraction(2 * n, n + 1);
    for (const auto &[w, c] : raised) {
        Q b = c * scale;
        for (int i = 0; i < l; ++i) {
            if (int v = y(w[i])) {
                Word a = w;
                a[i] += X - Y;
                out[a] += b * v;
            }
        }
    }
    for (const auto &[w, c] : same) {
        for (int i = 0; i < l; ++i) {
            if (int v = x(w[i]) - 2 * y(w[i])) {
                Word a = w;
                a[i] += X;
                out[a] += c * v;
            }
        }
    }
    if (j) {
        for (const auto &[w, c] : W[m - 1][n][l][j - 1]) {
            for (int i = 0; i < l; ++i) {
                int r = x(w[i]), s = y(w[i]);
                if (r == 0 || s < 2) continue;
                Word a = w;
                a[i] -= X + 2 * Y;
                if (l == 1 || a[i]) out[a] += c * fraction(r * s * (s - 1), 4);
            }
        }
    }
    for (const auto &[w, c] : split) {
        for (int i = 0; i < l - 1; ++i) {
            Word a = w;
            for (int h = l - 1; h > i + 1; --h) a[h] = a[h - 1];
            for (const auto &t : splits[x(w[i])][y(w[i])]) {
                a[i] = t.a;
                a[i + 1] = t.b;
                out[a] += c * t.value;
            }
        }
    }
    result.reserve(out.size());
    for (auto &[w, c] : out) {
        if (c == 0) continue;
        c /= m - 1;
        int p = 0, q = 0;
        for (int i = 0; i < l; ++i) {
            assert(w[i] || l == 1);
            p += x(w[i]);
            q += y(w[i]);
        }
        assert(p == m + 1 - 2 * (l + j) && q == n + 1 - 2 * (l + j));
        result.emplace_back(w, std::move(c));
    }
}

Q moyal(int m, int n, int j) {
    int k = 2 * j + 1;
    Q c = choose(m, k);
    for (int i = 0; i < k; ++i) c *= n - i;
    for (int i = 0; i < j; ++i) c /= 4;
    return c;
}

void build() {
    split_weights();
    for (int n = 1; n < 2 * top; ++n)
        W[1][n][1][0].push_back({Word{mode(0, n - 1)}, Q(n)});
    int checks = 0;
    for (int m = 2; m <= top; ++m) {
        // Descending l and j permit releasing each old sector after its
        // last use. Keep the smaller pure brackets for the projection.
        for (int n = m; n <= 2 * top - m; ++n) {
            for (int l = max_length; l >= 1; --l) {
                for (int j = (top + 2 - 3 * l) / 2; j >= 0; --j) {
                    if (m == top - 1 && n == top - 1) continue;
                    expand(m, n, l, j);
                    if (l == 1 && 2 * j < m) {
                        auto &p = W[m][n][l][j];
                        assert(p.size() == 1 && p[0].second == moyal(m, n, j));
                        ++checks;
                    }
                    if (n > top - 3)
                        Polynomial().swap(W[m - 1][n][l][j]);
                }
            }
        }
        for (int l = 1; l <= max_length; ++l) {
            for (int j = 0; j <= max_power; ++j) {
                Polynomial().swap(W[m - 1][2 * top - m + 1][l][j]);
                if (m - 1 > top - 3 && m % 2)
                    Polynomial().swap(W[m - 1][m - 1][l][j]);
            }
        }
    }
    std::cout << "Moyal checks " << checks << '\n';
}

#include "line_quartic.hpp"

bool use_quartic = false;

// The projection for an ordered word has D commutations left and A
// powers of sigma_2 left. For fixed D,A,length the two exponent sums
// must both be M=3D+2A-2L+2. Store only nonzero values.
using Tables = std::array<std::array<Map, max_length + 1>, max_power + 1>;
Tables previous, current;
Map bracket_cache;
int D, A, L, M;
long multisets, permutations, transpositions, rotations, ward_checks;

Q lookup(const Map &table, const Word &w) {
    auto it = table.find(w);
    return it == table.end() ? Q(0) : it->second;
}

Q lower(const Word &w, int n, int j) {
    if (n == 1) return Q(D == 1 && A == j && !w[0]);
    return lookup(previous[A - j][n], w);
}

Q poisson(const Word &w, int i) {
    int p = x(w[i]), q = y(w[i]), r = x(w[i + 1]), s = y(w[i + 1]);
    int c = p * s - q * r;
    if (!c) return 0;
    Word v = w;
    v[i] = mode(p + r - 1, q + s - 1);
    if (!v[i] && L > 2) return 0;
    for (int h = i + 1; h < L; ++h) v[h] = w[h + 1];
    return c * lower(v, L - 1, 0);
}

// Move the two sl_2 actions to spectator slots. The classical term is
// separately equivariant and already in poisson(). No mixed raw bracket
// is ever expanded as an ordered polynomial.
Q correction(Word w, int i) {
    int m = degree(w[i]), n = degree(w[i + 1]);
    if (m > n) {
        std::swap(w[i], w[i + 1]);
        return -correction(w, i);
    }
    if (m < 3) return 0;
    Word key = w;
    key[i] |= 0x8000;
    auto it = bracket_cache.find(key);
    if (it != bracket_cache.end()) return it->second;
    ++rotations;
    int p = x(w[i]), q = y(w[i]), r = x(w[i + 1]), s = y(w[i + 1]);
    Q out = 0;
    if (r) {
        w[i + 1] -= X - Y;
        if (q) {
            w[i] += X - Y;
            out -= q * correction(w, i);
            w[i] -= X - Y;
        }
        for (int h = 0; h < L; ++h) {
            if (h == i || h == i + 1 || !y(w[h])) continue;
            int b = y(w[h]);
            w[h] += X - Y;
            out -= b * correction(w, i);
            w[h] -= X - Y;
        }
        out /= s + 1;
    } else if (q) {
        w[i] += X - Y;
        for (int h = 0; h < L; ++h) {
            if (h == i || h == i + 1 || !x(w[h])) continue;
            int a = x(w[h]);
            w[h] -= X - Y;
            out -= a * correction(w, i);
            w[h] += X - Y;
        }
        out /= p + 1;
    } else {
        assert(m <= n && n <= M && M <= top - 3);
        for (int k = 1; k <= D - L + 2; ++k) {
            int len = L - 2 + k;
            Word v{};
            for (int h = 0; h < i; ++h) v[h] = w[h];
            for (int h = i + 2; h < L; ++h) v[h + k - 2] = w[h];
            for (int j = int(k == 1); j <= A; ++j) {
                for (const auto &[u, c] : W[m][n][k][j]) {
                    for (int h = 0; h < k; ++h) v[i + h] = u[h];
                    out += c * lower(v, len, j);
                }
            }
        }
    }
    if (bracket_cache.size() > 700000) bracket_cache.clear();
    bracket_cache.emplace(key, out);
    return out;
}

Q difference(const Word &w, int i) {
    if (L == D + 1 && !A) return poisson(w, i);
    return poisson(w, i) + correction(w, i);
}

// Lexicographic neighbors with one descent removed have already been
// evaluated. Subtract their mean over this multiset, since the linear
// projection kills the fully symmetric product. Check all adjacent
// identities, including edges not used in the recursion.
void orbit(Word w) {
    for (int j = 0; j < L; ++j)
        if (degree(w[j]) > M) return;
    ++multisets;
    Map values;
    Q mean = 0;
    do {
        Q a = 0;
        int i = use_quartic ? L - 2 : 0;
        if (use_quartic) {
            while (i >= 0 && w[i] <= w[i + 1]) --i;
        } else {
            while (i + 1 < L && w[i] <= w[i + 1]) ++i;
        }
        if (i >= 0 && i + 1 < L) {
            Word v = w;
            std::swap(v[i], v[i + 1]);
            a = values.at(v) + difference(w, i);
        }
        mean += a;
        values.emplace(w, std::move(a));
    } while (std::next_permutation(w.begin(), w.begin() + L));
    mean /= static_cast<long>(values.size());
    permutations += values.size();
    for (auto &[u, c] : values) c -= mean;
    for (const auto &[u, c] : values) {
        Word rev = u;
        std::reverse(rev.begin(), rev.begin() + L);
        assert(values.at(rev) == ((D & 1) ? -c : c));
        for (int i = 0; i + 1 < L; ++i) {
            if (u[i] >= u[i + 1]) continue;
            Word v = u;
            std::swap(v[i], v[i + 1]);
            assert(c - values.at(v) == difference(u, i));
            ++transpositions;
        }
        if (c != 0) current[A][L].emplace(u, c);
    }
}

void generate(Word w, int i, int a, int b, Letter minimum) {
    if (i == L - 1) {
        Letter t = mode(a, b);
        if (t >= minimum) {
            w[i] = t;
            orbit(w);
        }
        return;
    }
    int rest = L - i;
    for (int p = x(minimum); p * rest <= a; ++p) {
        int maxq = p * rest == a ? b / rest : b;
        for (int q = p == x(minimum) ? y(minimum) : 0; q <= maxq; ++q) {
            w[i] = mode(p, q);
            generate(w, i + 1, a - p, b - q, w[i]);
        }
    }
}

// Every possible nonzero term in an E Ward equation arises from a
// supported word by lowering one slot. Check each such equation once
// by selecting the first nonzero term. Rotation exchanges E and F.
void ward() {
    const auto &table = current[A][L];
    for (const auto &[w, c] : table) {
        Word flip = w;
        for (int k = 0; k < L; ++k) flip[k] = mode(y(w[k]), x(w[k]));
        assert(table.at(flip) == ((M & 1) ? -c : c));
        for (int i = 0; i < L; ++i) {
            if (!x(w[i])) continue;
            Word v = w;
            v[i] -= X - Y;
            Q sum = 0;
            bool first = true;
            for (int j = 0; j < L; ++j) {
                if (!y(v[j])) continue;
                int b = y(v[j]);
                v[j] += X - Y;
                auto it = table.find(v);
                v[j] -= X - Y;
                if (it == table.end()) continue;
                if (j < i) {
                    first = false;
                    break;
                }
                sum += b * it->second;
            }
            if (first) {
                assert(sum == 0);
                ++ward_checks;
            }
        }
    }
}

Q partial[max_depth + 1][max_power + 1][max_length + 1];

void project() {
    for (D = 1; D <= max_depth; ++D) {
        int highest = (top - 1 - 3 * (D + D % 2)) / 2;
        for (A = 0; A <= highest; ++A) {
            for (L = 2; L <= D + 1; ++L) {
                M = 3 * D + 2 * A - 2 * L + 2;
                multisets = permutations = transpositions = rotations = ward_checks = 0;
                generate(Word{}, 0, M, M, 1);
                ward();
                std::cout << "sector " << D << ' ' << A << ' ' << L << ' '
                          << multisets << ' ' << permutations << ' '
                          << current[A][L].size() << ' ' << transpositions << ' '
                          << rotations << ' ' << ward_checks << '\n';
                if (D % 2 == 0) {
                    for (int a = A; a <= highest; ++a) {
                        int d = 3 * D + 2 * a + 1;
                        for (const auto &[w, c] : W[d][d][L][a - A])
                            partial[D][a][L] += c * lookup(current[A][L], w);
                    }
                }
                Map().swap(bracket_cache);
                if (D == max_depth || (D % 2 == 0 && A > highest - 3))
                    Map().swap(current[A][L]);
            }
        }
        previous.swap(current);
        for (auto &row : current)
            for (auto &table : row) Map().swap(table);
    }
}

void report() {
    if (use_quartic) {
        assert(partial[4][0][3] == fraction(3783554284L, 848925));
        assert(partial[4][0][4] == fraction(3074610727733L, 373527000));
        assert(partial[4][0][5] == fraction(9193485341L, 53361000));
    } else {
        assert(partial[4][0][3] == fraction(112818306339L, 16035250));
        assert(partial[4][0][4] == fraction(232352706819L, 41503000));
        assert(partial[4][0][5] == fraction(68446653229L, 302379000));
    }
    for (int d = 1; d <= top; d += 2) {
        for (int power = 0; 3 * power < d; power += 2) {
            int a = (d - 1 - 3 * power) / 2;
            Q total = 0;
            if (!power) {
                total = moyal(d, d, a);
            } else {
                std::cout << "by-size " << d << ' ' << power;
                for (int l = 2; l <= power + 1; ++l) {
                    total += partial[power][a][l];
                    std::cout << ' ' << partial[power][a][l];
                }
                std::cout << '\n';
            }
            Q normalized = total;
            for (int i = 1; i <= d; ++i) normalized /= i * i;
            std::cout << "coefficient " << d << ' ' << a << ' ' << power
                      << ' ' << total << ' ' << normalized;
            for (int i = 0; i < power / 2; ++i) normalized *= -1536;
            for (int i = 0; i < a; ++i) normalized *= 24;
            std::cout << ' ' << normalized << '\n';
        }
    }
}
}  // namespace

int main(int argc, char **argv) {
    if (argc == 2 && std::string_view(argv[1]) == "--quartic")
        use_quartic = true;
    else
        assert(argc == 1);
    if (use_quartic)
        build_quartic();
    else
        build();
    project();
    report();
}

// Integrate the full 24-row linear minor by exterior products on its quotient.
// Build with -ftrapv. Inputs from residue.py, determinant convention current_minor.py.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <map>
#include <utility>
#include <vector>

namespace {
using I = std::int64_t;
using Wide = __int128;
using Vec = std::array<int, 5>;
using Matrix = std::array<std::array<I, 24>, 64>;
int cycle[16][3], chain[16], direction[16], flow[16][10];
int slot(int r, int j) {
    return j < 3 ? 3 * r + j : 9 + 3 * (j - 3) + r;
}

int exterior(int i, int j) {
    int minus = 0;
    while (i) {
        minus ^= __builtin_parity(((i & -i) - 1) & j);
        i &= i - 1;
    }
    return minus ? -1 : 1;
}
int wedge_sign[256][256];
struct Form {
    I a[256]{};
    int support[256], size = 0;
    void clear() {
        for (int j = 0; j < size; ++j) a[support[j]] = 0;
        size = 0;
    }
    void scan(const std::vector<int>& slots) {
        size = 0;
        for (int i : slots)
            if (a[i]) support[size++] = i;
    }
};
std::vector<int> masks[9];
constexpr int start = 6 * 8;
constexpr int capacity = 1100;
Form p[capacity];
int degree[capacity];
int next_form;
struct Join { int x, y, z; };
struct Term { int x, y; I scalar; };
std::vector<Term> terms;
std::vector<Join> plan;
std::map<std::pair<int, int>, int> lookup;
int join(int x, int y) {
    if (!degree[x]) return y;
    if (!degree[y]) return x;
    if (auto it = lookup.find({x, y}); it != lookup.end()) return it->second;
    int z = next_form++;
    assert(z < capacity);
    degree[z] = degree[x] + degree[y];
    plan.push_back({x, y, z});
    return lookup[{x, y}] = z;
}
void prepare(int n) {
    terms.clear();
    plan.clear();
    lookup.clear();
    next_form = start;
    for (int i = 0; i < start; ++i) degree[i] = __builtin_popcount(i % 8);
    for (int i = 0; i < n; ++i) {
        int x[6];
        I scalar;
        for (int j = 0; j < 6; ++j) {
            std::cin >> x[j];
            assert(0 <= x[j] && x[j] < 7);
            x[j] += 8 * j;
        }
        std::cin >> scalar;
        int a = join(join(x[0], x[1]), x[2]);
        int b = join(join(x[3], x[4]), x[5]);
        assert(degree[a] + degree[b] == 8);
        terms.push_back({a, b, scalar});
    }
}

// A change of basis by fraction-free elimination. Every projected row
// contains an extra factor of the pivot minor.
I reduce(Matrix& A) {
    I previous = 1;
    int sign = 1;
    for (int k = 0; k < 16; ++k) {
        int j = k;
        while (j < 24 && !A[k][j]) ++j;
        if (j == 24) return 0;
        if (j != k) {
            for (auto& row : A) std::swap(row[k], row[j]);
            sign = -sign;
        }
        I d = A[k][k];
        for (int i = k + 1; i < 64; ++i) {
            if (A[i][k] == 0 && d == previous) continue;
            for (int l = k + 1; l < 24; ++l) {
                I numerator = d * A[i][l] - A[i][k] * A[k][l];
                assert(numerator % previous == 0);
                A[i][l] = numerator / previous;
            }
        }
        previous = d;
    }
    return previous * sign;
}

void moments(const Matrix& A) {
    for (int j = 0; j < next_form; ++j) p[j].clear();
    for (int e = 0; e < 16; ++e) {
        int k = 8 * chain[e];
        for (int r = 0; r < 3; ++r) {
            const I* x = &A[16 + 3 * e + r][16];
            for (int j = 0; j < 8; ++j) {
                if (!x[j]) continue;
                p[k + (1 << r)].a[1 << j] += direction[e] * x[j];
                for (int s = r + 1; s < 3; ++s) {
                    const I* y = &A[16 + 3 * e + s][16];
                    auto& a = p[k + (1 << r) + (1 << s)].a;
                    for (int l = 0; l < 8; ++l)
                        if (l != j && y[l]) a[(1 << j) | (1 << l)] += (l > j ? 1 : -1) * x[j] * y[l];
                }
            }
        }
    }
    for (int k = 0; k < start; k += 8) {
        for (int r = 0; r < 3; ++r) {
            auto& x = p[k + (1 << r)];
            x.scan(masks[1]);
            for (int s = r + 1; s < 3; ++s) {
                auto& y = p[k + (1 << s)];
                auto& z = p[k + (1 << r) + (1 << s)];
                for (int j = 0; j < x.size; ++j) {
                    int i = x.support[j];
                    for (int h : masks[1])
                        if (h != i && y.a[h]) z.a[h | i] += (h > i ? 1 : -1) * x.a[i] * y.a[h];
                }
                z.scan(masks[2]);
            }
        }
    }
}

I evaluate(const Vec* src) {
    Matrix A{};
    for (int e = 0; e < 16; ++e) {
        int b[8] = {cycle[e][0], cycle[e][1], cycle[e][2]};
        for (int i = 0; i < 10; ++i)
            if (flow[e][i])
                for (int j = 0; j < 5; ++j) b[3 + j] += flow[e][i] * src[i][j];
        for (int r = 0; r < 3; ++r) {
            for (int j = 0; j < 8; ++j) {
                A[e][slot(r, j)] = cycle[e][r] * b[j];
                A[16 + 3 * e + r][slot(r, j)] = b[j];
            }
        }
    }
    I d = reduce(A);
    if (!d) return 0;
    moments(A);
    for (auto [first, second, dest] : plan) {
        auto& x = p[first];
        auto& y = p[second];
        auto& z = p[dest];
        if (!x.size || !y.size) continue;
        for (int i = 0; i < x.size; ++i) {
            int u = x.support[i];
            for (int j = 0; j < y.size; ++j) {
                int v = y.support[j];
                if (!(u & v)) z.a[u | v] += wedge_sign[u][v] * x.a[u] * y.a[v];
            }
        }
        z.scan(masks[degree[dest]]);
    }
    Wide answer = 0;
    for (auto [first, second, scalar] : terms) {
        auto& x = p[first];
        auto& y = p[second];
        if (!x.size || !y.size) continue;
        Wide v = 0;
        for (int i = 0; i < x.size; ++i) {
            int u = x.support[i];
            v += Wide(wedge_sign[u][255 ^ u]) * x.a[u] * y.a[255 ^ u];
        }
        answer += scalar * v;
    }
    for (int i = 0; i < 7; ++i) {
        assert(answer % d == 0);
        answer /= d;
    }
    assert(answer == I(answer));
    return I(answer);
}
} // namespace

int main() {
    for (int a = 0; a < 256; ++a) {
        masks[__builtin_popcount(a)].push_back(a);
        for (int b = 0; b < 256; ++b) wedge_sign[a][b] = exterior(a, b);
    }
    int n, count;
    while (std::cin >> n >> count) {
        for (int e = 0; e < 16; ++e) {
            std::cin >> chain[e] >> direction[e];
            for (int& x : cycle[e]) std::cin >> x;
            for (int& x : flow[e]) std::cin >> x;
            assert(0 <= chain[e] && chain[e] < 6);
        }
        prepare(n);
        for (int i = 0; i < count; ++i) {
            Vec src[10];
            for (auto& v : src)
                for (auto& x : v) std::cin >> x;
            assert(std::cin);
            std::cout << evaluate(src) << '\n';
        }
        std::cout.flush();
    }
}
